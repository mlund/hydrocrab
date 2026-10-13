// SPDX-License-Identifier: MIT OR Apache-2.0

//! Diffusion tensor at the centre of diffusion (`docs/re/friction_diffusion.md`).

use crate::Error;
use crate::friction::Friction;
use nalgebra::{Matrix3, Matrix6, Vector3};

/// Smallest/largest rotational diffusion eigenvalue below which one rotation is effectively
/// frictionless. Must stay well below HYDROPRO's 10⁻⁴ rotation floor, which legacy relies on.
const DEGENERATE_ROTATION: f64 = 1e-9;

/// 6×6 diffusion tensor referred to the centre of diffusion.
pub struct Diffusion {
    translation: Matrix3<f64>,
    rotation: Matrix3<f64>,
    centre: Vector3<f64>,
}

impl Diffusion {
    pub fn from_friction(friction: &Friction, kt: f64) -> Result<Self, Error> {
        let at_origin = friction
            .0
            .cholesky()
            .ok_or(Error::DegenerateRotation)?
            .inverse()
            * kt;
        let [[tt, tr], [rt, rr]] = blocks(&at_origin);
        // The rotational block doesn't depend on the reference point.
        let eigen = rr.symmetric_eigenvalues();
        if eigen.min() < DEGENERATE_ROTATION * eigen.max() {
            return Err(Error::DegenerateRotation);
        }
        // Where translation–rotation coupling becomes symmetric.
        let axial = Vector3::new(
            rt[(1, 2)] - rt[(2, 1)],
            rt[(2, 0)] - rt[(0, 2)],
            rt[(0, 1)] - rt[(1, 0)],
        );
        let lever = Matrix3::identity() * rr.trace() - rr;
        let centre = lever.try_inverse().ok_or(Error::DegenerateRotation)? * axial;
        let u = centre.cross_matrix();
        Ok(Self {
            translation: tt - u * rr * u + tr * u - u * rt,
            rotation: rr,
            centre,
        })
    }

    pub fn translational(&self) -> f64 {
        self.translation.trace() / 3.0
    }

    pub fn rotational(&self) -> f64 {
        self.rotation.trace() / 3.0
    }

    pub fn centre(&self) -> [f64; 3] {
        self.centre.into()
    }

    /// The five rotational relaxation times of a rigid body (Favro 1960), longest first.
    pub fn relaxation_times(&self) -> [f64; 5] {
        let mut eigen: [f64; 3] = self.rotation.symmetric_eigenvalues().into();
        eigen.sort_by(f64::total_cmp);
        let [l1, l2, l3] = eigen;
        let mean = self.rotational();
        let anisotropy = (0.5 * ((l1 - l2).powi(2) + (l1 - l3).powi(2) + (l2 - l3).powi(2))).sqrt();
        [
            1.0 / (6.0 * mean - 2.0 * anisotropy),
            1.0 / (3.0 * (mean + l1)),
            1.0 / (3.0 * (mean + l2)),
            1.0 / (3.0 * (mean + l3)),
            1.0 / (6.0 * mean + 2.0 * anisotropy),
        ]
    }
}

/// `5 / Σ 1/τₖ`.
pub fn harmonic_mean(times: &[f64; 5]) -> f64 {
    5.0 / times.iter().map(|t| t.recip()).sum::<f64>()
}

/// `[[tt, tr], [rt, rr]]`.
fn blocks(m: &Matrix6<f64>) -> [[Matrix3<f64>; 2]; 2] {
    let block = |r, c| m.fixed_view::<3, 3>(r, c).into_owned();
    [[block(0, 0), block(0, 3)], [block(3, 0), block(3, 3)]]
}
