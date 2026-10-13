// SPDX-License-Identifier: MIT OR Apache-2.0

//! Intrinsic viscosity (`docs/re/viscosity.md`).
//!
//! The orientation-averaged power dissipated by beads held rigidly in a straining flow, per
//! unit squared strain rate, is `P = −T₁/30 + (T₂ + T₃)/20` with `T₁ = Σ ρᵢᵀCᵢⱼρⱼ`,
//! `T₂ = Σ tr(Cᵢⱼ) ρᵢ·ρⱼ`, `T₃ = Σ ρⱼᵀCᵢⱼρᵢ`, `C = B⁻¹`, `ρ = r − x`. HYDROPRO evaluates it at
//! the viscosity centre `x` that minimises it.

use crate::Error;
use crate::mobility::{BASIS, Gram};
use nalgebra::{Matrix3, Matrix4, SMatrix};

/// Per-molecule `[η]·M/N_A` (m³), i.e. `P/η`.
pub fn intrinsic_viscosity_volume(gram: &Gram, viscosity: f64) -> Result<f64, Error> {
    Ok(minimum_dissipation(&dissipation_form(gram))? / viscosity)
}

/// `P = zᵀQz` with `z = (1, x)`.
fn dissipation_form(gram: &Gram) -> Matrix4<f64> {
    let g = &gram.0;
    let bilinear = |u: &Shift, v: &Shift| u.transpose() * g * v;
    let positions: Shift = (0..3).map(|a| shifted(a, a)).sum();
    let mut q = bilinear(&positions, &positions) * (-1.0 / 30.0);
    for a in 0..3 {
        for b in 0..3 {
            q += (bilinear(&shifted(a, b), &shifted(a, b))
                + bilinear(&shifted(a, b), &shifted(b, a)))
                / 20.0;
        }
    }
    0.5 * (q + q.transpose())
}

/// Basis coefficients of a 3N vector as a linear function of `z = (1, x)`.
type Shift = SMatrix<f64, BASIS, 4>;

/// Component `a` of every bead holding `rᵢ_b − x_b`.
fn shifted(a: usize, b: usize) -> Shift {
    let mut s = Shift::zeros();
    s[(3 * a + b, 0)] = 1.0;
    s[(9 + a, 1 + b)] = -1.0;
    s
}

/// Minimum over x of `zᵀQz`: the Schur complement `Q₀₀ − qᵀ Q₁₁⁻¹ q`.
fn minimum_dissipation(q: &Matrix4<f64>) -> Result<f64, Error> {
    let q11: Matrix3<f64> = q.fixed_view::<3, 3>(1, 1).into_owned();
    let q01 = q.fixed_view::<3, 1>(1, 0);
    let solved = q11.cholesky().ok_or(Error::IndefiniteMobility)?.solve(&q01);
    // Exactly zero for one sphere, where rounding can dip below.
    Ok((q[(0, 0)] - q01.dot(&solved)).max(0.0))
}
