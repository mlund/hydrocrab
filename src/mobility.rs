// SPDX-License-Identifier: MIT OR Apache-2.0

//! Hydrodynamic interaction between beads (`docs/re/rpy.md`), reduced to a 12×12 matrix.
//!
//! Every property needs only `Vᵀ B⁻¹ V`, the bead friction `B⁻¹` projected on 12 vectors
//! built from bead positions, so the 3N×3N mobility `B` is factorised once and dropped.

use crate::{Bead, Error};
use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::cholesky::llt::factor::{cholesky_in_place, cholesky_in_place_scratch};
use faer::linalg::triangular_solve::solve_lower_triangular_in_place;
use faer::{Mat, MatRef, Par};
use nalgebra::{Matrix3, SMatrix};
use std::f64::consts::PI;

/// Pairs closer than this fraction of contact use the overlap form; HYDROPRO's threshold.
const OVERLAP_THRESHOLD: f64 = 1.01;

pub const BASIS: usize = 12;

/// `Vᵀ B⁻¹ V` over the basis: index `3a + b` is the 3N vector holding `rᵢ_b` in component
/// `a` of every bead i; index `9 + a` holds 1 in component `a`. Rigid motions and straining
/// flows about the origin are linear combinations of these.
pub struct Gram(pub SMatrix<f64, BASIS, BASIS>);

impl Gram {
    pub fn new(beads: &[Bead], viscosity: f64) -> Result<Self, Error> {
        let parallelism = parallelism();
        let mut factor = lower_supermatrix(beads, viscosity)?;
        let scratch_size =
            cholesky_in_place_scratch::<f64>(factor.nrows(), parallelism, Default::default());
        let mut scratch = MemBuffer::try_new(scratch_size).map_err(|_| Error::OutOfMemory)?;
        // In place, so the 3N×3N matrix exists once: it dominates memory for large models.
        cholesky_in_place(
            factor.as_mut(),
            Default::default(),
            parallelism,
            MemStack::new(&mut scratch),
            Default::default(),
        )
        .map_err(|_| Error::IndefiniteMobility)?;

        // Vᵀ(LLᵀ)⁻¹V = YᵀY with Y = L⁻¹V: one triangular solve instead of two.
        let mut y = basis_vectors(beads);
        solve_lower_triangular_in_place(factor.as_ref(), y.as_mut(), parallelism);
        let gram = y.transpose() * &y;
        Ok(Self(SMatrix::from_fn(|i, j| gram[(i, j)])))
    }
}

#[cfg(feature = "parallel")]
fn parallelism() -> Par {
    Par::rayon(0) // all cores
}

#[cfg(not(feature = "parallel"))]
const fn parallelism() -> Par {
    Par::Seq
}

/// Lower triangle of the 3N×3N mobility; the factorisation never reads the upper part.
fn lower_supermatrix(beads: &[Bead], viscosity: f64) -> Result<Mat<f64>, Error> {
    let n = 3 * beads.len();
    // Fallible, since this one matrix decides whether a large model fits (e.g. 4 GB on wasm32).
    let mut b = Mat::<f64>::new();
    b.try_reserve(n, n).map_err(|_| Error::OutOfMemory)?;
    b.resize_with(n, n, |_, _| 0.0);
    for (j, bj) in beads.iter().enumerate() {
        let self_mobility = Matrix3::identity() / (6.0 * PI * viscosity * bj.radius);
        put_block(&mut b, j, j, &self_mobility);
        for (i, bi) in beads.iter().enumerate().skip(j + 1) {
            put_block(&mut b, i, j, &pair_mobility(bi, bj, viscosity));
        }
    }
    Ok(b)
}

/// Rotne–Prager–Yamakawa tensor for unequal radii; overlapping pairs use the equal-radius
/// overlap form at the radius of equal total volume.
fn pair_mobility(bi: &Bead, bj: &Bead, viscosity: f64) -> Matrix3<f64> {
    let separation = bj.centre() - bi.centre();
    let r = separation.norm();
    let rr = separation * separation.transpose() / (r * r);
    let identity = Matrix3::identity();
    if (bi.radius + bj.radius) / r > OVERLAP_THRESHOLD {
        let a = f64::cbrt(0.5 * (bi.radius.powi(3) + bj.radius.powi(3)));
        (identity * (1.0 - 9.0 * r / (32.0 * a)) + rr * (3.0 * r / (32.0 * a)))
            / (6.0 * PI * viscosity * a)
    } else {
        let s = (bi.radius.powi(2) + bj.radius.powi(2)) / r.powi(2);
        (identity * (1.0 + s / 3.0) + rr * (1.0 - s)) / (8.0 * PI * viscosity * r)
    }
}

fn put_block(b: &mut Mat<f64>, i: usize, j: usize, block: &Matrix3<f64>) {
    let source = MatRef::from_column_major_slice(block.as_slice(), 3, 3);
    b.as_mut()
        .submatrix_mut(3 * i, 3 * j, 3, 3)
        .copy_from(source);
}

fn basis_vectors(beads: &[Bead]) -> Mat<f64> {
    let mut v = Mat::<f64>::zeros(3 * beads.len(), BASIS);
    for (i, bead) in beads.iter().enumerate() {
        let mut rows = v.as_mut().subrows_mut(3 * i, 3);
        for (a, b) in (0..3).flat_map(|a| (0..3).map(move |b| (a, b))) {
            rows[(a, 3 * a + b)] = bead.position[b];
        }
        for a in 0..3 {
            rows[(a, 9 + a)] = 1.0;
        }
    }
    v
}
