// SPDX-License-Identifier: MIT OR Apache-2.0

//! Rigid-body friction (`docs/re/friction_diffusion.md`).

use crate::mobility::{BASIS, Gram};
use nalgebra::{Matrix3, Matrix6, SMatrix};

/// 6×6 friction about the coordinate origin, ordered (translation, rotation).
pub struct Friction(pub Matrix6<f64>);

impl Friction {
    /// Bead velocities of rigid motion (u, ω) are `u + ω × rᵢ`; as basis combinations that is
    /// `T (u, ω)`, so `F = Tᵀ G T`.
    pub fn rigid_body(gram: &Gram) -> Self {
        let t = rigid_motion_basis();
        Self(t.transpose() * gram.0 * t)
    }

    /// Adds `fraction · tr(Ξrr) I` to rotation (HYDROPRO's floor; `docs/re/quirks.md` #3).
    pub fn add_rotation_floor(&mut self, fraction: f64) {
        let floor = fraction * self.0.fixed_view::<3, 3>(3, 3).trace();
        self.add_to_rotation(floor);
    }

    /// Adds `value · I` to rotational friction.
    pub fn add_to_rotation(&mut self, value: f64) {
        let mut rotation = self.0.fixed_view_mut::<3, 3>(3, 3);
        rotation += Matrix3::identity() * value;
    }
}

/// Columns 0–2: translation `e_c` = basis `9 + c`. Columns 3–5: rotation about `e_c`, whose
/// component `a` at bead i is `(e_c × rᵢ)_a = Σ_b ε_acb rᵢ_b` = basis `3a + b` weighted by `ε_acb`.
fn rigid_motion_basis() -> SMatrix<f64, BASIS, 6> {
    SMatrix::from_fn(|row, column| match column {
        c if c < 3 => f64::from(u8::from(row == 9 + c)),
        c if row < 9 => levi_civita(row / 3, c - 3, row % 3),
        _ => 0.0,
    })
}

const fn levi_civita(i: usize, j: usize, k: usize) -> f64 {
    match (i, j, k) {
        (0, 1, 2) | (1, 2, 0) | (2, 0, 1) => 1.0,
        (0, 2, 1) | (2, 1, 0) | (1, 0, 2) => -1.0,
        _ => 0.0,
    }
}
