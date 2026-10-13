// SPDX-License-Identifier: MIT OR Apache-2.0

//! Physical properties and their equivalent-sphere radii (`docs/re/units_radii.md`).

use crate::constants::Policy;
use crate::diffusion::harmonic_mean;
use crate::geometry::Geometry;
use crate::hydrodynamics::Hydrodynamics;
use crate::{Conditions, EquivalentRadii, Properties};
use std::f64::consts::PI;

pub fn properties(
    h: &Hydrodynamics,
    g: &Geometry,
    conditions: &Conditions,
    policy: &Policy,
) -> Properties {
    let radii = Sphere::new(conditions, policy).equivalent_radii(h, g);
    assemble(h, g, radii, conditions, policy)
}

/// `Properties` with radii supplied, e.g. extrapolated ones.
pub fn assemble(
    h: &Hydrodynamics,
    g: &Geometry,
    equivalent_radii: EquivalentRadii,
    conditions: &Conditions,
    policy: &Policy,
) -> Properties {
    Properties {
        translational_diffusion: h.translational_diffusion,
        rotational_diffusion: h.rotational_diffusion,
        centre_of_diffusion: h.centre_of_diffusion,
        relaxation_times: h.relaxation_times,
        harmonic_mean_relaxation_time: h.harmonic_mean_relaxation_time,
        intrinsic_viscosity: h.intrinsic_viscosity,
        sedimentation_coefficient: sedimentation_coefficient(
            h.translational_diffusion,
            conditions,
            policy,
        ),
        longest_distance: g.longest_distance,
        radius_of_gyration: g.radius_of_gyration,
        volume: g.volume,
        equivalent_radii,
    }
}

/// Converts each property to the radius of a sphere with that property, and back.
pub struct Sphere {
    kt: f64,
    viscosity: f64,
    /// `M / N_A`: mass of one molecule (kg).
    molecular_mass: f64,
    cube_root: fn(f64) -> f64,
    harmonic_radius_of_mean_time: bool,
}

impl Sphere {
    pub fn new(conditions: &Conditions, policy: &Policy) -> Self {
        Self {
            kt: policy.boltzmann * conditions.temperature,
            viscosity: conditions.viscosity,
            molecular_mass: conditions.molar_mass / policy.avogadro,
            cube_root: policy.cube_root,
            harmonic_radius_of_mean_time: policy.harmonic_radius_of_mean_time,
        }
    }

    pub fn equivalent_radii(&self, h: &Hydrodynamics, g: &Geometry) -> EquivalentRadii {
        let rotation = h.relaxation_times.map(|tau| self.rotation_radius(tau));
        EquivalentRadii {
            translation: self.translation_radius(h.translational_diffusion),
            gyration: self.gyration_radius(g.radius_of_gyration),
            volume: self.volume_radius(g.volume),
            rotation,
            rotation_harmonic: if self.harmonic_radius_of_mean_time {
                self.rotation_radius(h.harmonic_mean_relaxation_time)
            } else {
                harmonic_mean(&rotation)
            },
            intrinsic_viscosity: self.viscosity_radius(h.intrinsic_viscosity),
            longest_distance: g.longest_distance / 2.0,
        }
    }

    /// Stokes: `D_t = kT / 6πηa`.
    pub fn translation_radius(&self, diffusion: f64) -> f64 {
        self.kt / (6.0 * PI * self.viscosity * diffusion)
    }

    pub fn translational_diffusion(&self, radius: f64) -> f64 {
        self.kt / (6.0 * PI * self.viscosity * radius)
    }

    /// Each relaxation mode of a sphere: `τ = 8πηa³ / 6kT`.
    pub fn rotation_radius(&self, tau: f64) -> f64 {
        (self.cube_root)(6.0 * self.kt * tau / (8.0 * PI * self.viscosity))
    }

    pub fn relaxation_time(&self, radius: f64) -> f64 {
        8.0 * PI * self.viscosity * radius.powi(3) / (6.0 * self.kt)
    }

    /// `D_r = kT / 8πηa³`.
    pub fn rotational_diffusion_radius(&self, diffusion: f64) -> f64 {
        (self.cube_root)(self.kt / (8.0 * PI * self.viscosity * diffusion))
    }

    pub fn rotational_diffusion(&self, radius: f64) -> f64 {
        self.kt / (8.0 * PI * self.viscosity * radius.powi(3))
    }

    /// Einstein: `[η] = 10π a³ / 3m` per molecular mass `m`.
    pub fn viscosity_radius(&self, intrinsic_viscosity: f64) -> f64 {
        (self.cube_root)(3.0 * intrinsic_viscosity * self.molecular_mass / (10.0 * PI))
    }

    pub fn intrinsic_viscosity(&self, radius: f64) -> f64 {
        10.0 * PI * radius.powi(3) / (3.0 * self.molecular_mass)
    }

    pub fn volume_radius(&self, volume: f64) -> f64 {
        (self.cube_root)(3.0 * volume / (4.0 * PI))
    }

    pub fn volume(radius: f64) -> f64 {
        4.0 / 3.0 * PI * radius.powi(3)
    }

    /// Solid sphere: `R_g² = 3a²/5`.
    pub fn gyration_radius(&self, radius_of_gyration: f64) -> f64 {
        (5.0_f64 / 3.0).sqrt() * radius_of_gyration
    }

    pub fn radius_of_gyration(radius: f64) -> f64 {
        radius / (5.0_f64 / 3.0).sqrt()
    }
}

/// `s = M (1 − v̄ρ) D_t / RT` (s).
fn sedimentation_coefficient(
    translational_diffusion: f64,
    conditions: &Conditions,
    policy: &Policy,
) -> f64 {
    let buoyancy = 1.0 - conditions.specific_volume * conditions.solvent_density;
    conditions.molar_mass * buoyancy * translational_diffusion
        / (policy.gas_constant * conditions.temperature)
}
