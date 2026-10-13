// SPDX-License-Identifier: MIT OR Apache-2.0

//! Hydrodynamic properties of a rigid bead model, before any sphere-equivalent conversion.

use crate::constants::Policy;
use crate::diffusion::{self, Diffusion};
use crate::friction::Friction;
use crate::mobility::Gram;
use crate::{Bead, Conditions, Error, viscosity};
use nalgebra::Vector3;

pub struct Hydrodynamics {
    pub translational_diffusion: f64,
    pub rotational_diffusion: f64,
    pub centre_of_diffusion: [f64; 3],
    pub relaxation_times: [f64; 5],
    pub harmonic_mean_relaxation_time: f64,
    pub intrinsic_viscosity: f64,
}

impl Hydrodynamics {
    /// `volume_correction` adds the bead volumes' own rotational friction and viscosity.
    pub fn of_beads(
        beads: &[Bead],
        conditions: &Conditions,
        policy: &Policy,
        volume_correction: bool,
    ) -> Result<Self, Error> {
        let origin = if policy.centre_on_centroid {
            centroid(beads)
        } else {
            Vector3::zeros()
        };
        let centred: Vec<Bead> = beads
            .iter()
            .map(|b| Bead {
                position: (b.centre() - origin).into(),
                ..*b
            })
            .collect();
        let bead_volume_sum = if volume_correction {
            beads.iter().map(Bead::volume).sum()
        } else {
            0.0
        };

        let gram = Gram::new(&centred, conditions.viscosity)?;
        let mut friction = Friction::rigid_body(&gram);
        friction.add_to_rotation(6.0 * conditions.viscosity * bead_volume_sum);
        friction.add_rotation_floor(policy.rotation_floor);
        let diffusion =
            Diffusion::from_friction(&friction, policy.boltzmann * conditions.temperature)?;
        let relaxation_times = diffusion.relaxation_times();
        let viscosity_volume = viscosity::intrinsic_viscosity_volume(&gram, conditions.viscosity)?
            + 2.5 * bead_volume_sum;
        Ok(Self {
            translational_diffusion: diffusion.translational(),
            rotational_diffusion: diffusion.rotational(),
            centre_of_diffusion: (Vector3::from(diffusion.centre()) + origin).into(),
            relaxation_times,
            harmonic_mean_relaxation_time: diffusion::harmonic_mean(&relaxation_times),
            intrinsic_viscosity: viscosity_volume * policy.avogadro / conditions.molar_mass,
        })
    }
}

fn centroid(beads: &[Bead]) -> Vector3<f64> {
    beads.iter().map(Bead::centre).sum::<Vector3<f64>>() / beads.len().max(1) as f64
}
