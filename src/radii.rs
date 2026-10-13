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
        equivalent_radii: equivalent_radii(h, g, conditions, policy),
    }
}

fn equivalent_radii(
    h: &Hydrodynamics,
    g: &Geometry,
    conditions: &Conditions,
    policy: &Policy,
) -> EquivalentRadii {
    let kt = policy.boltzmann * conditions.temperature;
    let eta = conditions.viscosity;
    let cube_root = policy.cube_root;
    // Sphere rotation: τ = 4πηa³/(3kT) for each of the five relaxation modes.
    let rotation_radius = |tau: f64| cube_root(6.0 * kt * tau / (8.0 * PI * eta));
    let rotation = h.relaxation_times.map(rotation_radius);
    let rotation_harmonic = if policy.harmonic_radius_of_mean_time {
        rotation_radius(h.harmonic_mean_relaxation_time)
    } else {
        harmonic_mean(&rotation)
    };
    EquivalentRadii {
        translation: kt / (6.0 * PI * eta * h.translational_diffusion),
        gyration: (5.0_f64 / 3.0).sqrt() * g.radius_of_gyration,
        volume: cube_root(3.0 * g.volume / (4.0 * PI)),
        rotation,
        rotation_harmonic,
        // Einstein sphere: [η] = 10πN_A a³/(3M).
        intrinsic_viscosity: cube_root(
            3.0 * h.intrinsic_viscosity * conditions.molar_mass / (10.0 * PI * policy.avogadro),
        ),
        longest_distance: g.longest_distance / 2.0,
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
