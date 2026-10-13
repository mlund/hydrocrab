// SPDX-License-Identifier: MIT OR Apache-2.0

//! Shell models at several minibead radii σ, extrapolated to σ → 0
//! (`docs/re/extrapolation.md`).

use crate::constants::Policy;
use crate::diffusion::harmonic_mean;
use crate::geometry::Geometry;
use crate::hydrodynamics::Hydrodynamics;
use crate::radii::{self, Sphere};
use crate::shell::Filling;
use crate::{Bead, Conditions, EquivalentRadii, Error, Properties};
use nalgebra::Vector3;

/// Radii fitted against σ, in this order.
const TRANSLATION: usize = 0;
const GYRATION: usize = 1;
const VOLUME: usize = 2;
const VISCOSITY: usize = 3;
const ROTATIONAL_DIFFUSION: usize = 4;
const ROTATION: usize = 5; // five relaxation modes from here

/// `sigmas` largest first; the last also supplies what isn't extrapolated.
pub fn shell_model(
    primary: &[Bead],
    sigmas: &[f64],
    conditions: &Conditions,
    policy: &Policy,
) -> Result<Properties, Error> {
    let sphere = Sphere::new(conditions, policy);
    let mut samples: Vec<(f64, [f64; 10])> = Vec::with_capacity(sigmas.len());
    let mut smallest = None;
    for &sigma in sigmas {
        let filling = Filling::new(primary, sigma)?;
        let shell = filling.shell();
        if shell.is_empty() {
            return Err(Error::EmptyShell);
        }
        let hydrodynamics = Hydrodynamics::of_beads(&shell, conditions, policy, false)?;
        let volume = filling.len() as f64 * policy.filling_volume_per_sphere * sigma.powi(3);
        let rotation = hydrodynamics
            .relaxation_times
            .map(|tau| sphere.rotation_radius(tau));
        let [r1, r2, r3, r4, r5] = rotation;
        let fitted = [
            sphere.translation_radius(hydrodynamics.translational_diffusion),
            sphere.gyration_radius(filling.radius_of_gyration()),
            sphere.volume_radius(volume),
            sphere.viscosity_radius(hydrodynamics.intrinsic_viscosity),
            sphere.rotational_diffusion_radius(hydrodynamics.rotational_diffusion),
            r1,
            r2,
            r3,
            r4,
            r5,
        ];
        samples.push((sigma, fitted));
        smallest = Some((hydrodynamics, harmonic_mean(&rotation), filling.shift));
    }
    let (last, last_rotation_harmonic, shift) = smallest.ok_or(Error::InvalidModel)?;
    let at_zero: [f64; 10] =
        std::array::from_fn(|q| intercept(samples.iter().map(|(sigma, radii)| (*sigma, radii[q]))));

    let rotation: [f64; 5] = std::array::from_fn(|k| at_zero[ROTATION + k]);
    let relaxation_times = rotation.map(|a| sphere.relaxation_time(a));
    let harmonic_mean_relaxation_time = harmonic_mean(&relaxation_times);
    let rotational_diffusion = if policy.extrapolate_rotational_diffusion {
        sphere.rotational_diffusion(at_zero[ROTATIONAL_DIFFUSION])
    } else {
        last.rotational_diffusion
    };
    // HYDROPRO reports it in the filling's shifted frame (quirk #13).
    let centre_shift = if policy.shell_centre_in_input_frame {
        shift
    } else {
        Vector3::zeros()
    };
    let longest_distance =
        Geometry::longest_distance(primary, policy.longest_distance_includes_single_beads);

    let radii = EquivalentRadii {
        translation: at_zero[TRANSLATION],
        gyration: at_zero[GYRATION],
        volume: at_zero[VOLUME],
        rotation,
        rotation_harmonic: if policy.harmonic_radius_of_mean_time {
            sphere.rotation_radius(harmonic_mean_relaxation_time)
        } else {
            last_rotation_harmonic
        },
        intrinsic_viscosity: at_zero[VISCOSITY],
        longest_distance: longest_distance / 2.0,
    };
    let hydrodynamics = Hydrodynamics {
        translational_diffusion: sphere.translational_diffusion(radii.translation),
        rotational_diffusion,
        centre_of_diffusion: (Vector3::from(last.centre_of_diffusion) + centre_shift).into(),
        relaxation_times,
        harmonic_mean_relaxation_time,
        intrinsic_viscosity: sphere.intrinsic_viscosity(radii.intrinsic_viscosity),
    };
    let geometry = Geometry {
        volume: Sphere::volume(radii.volume),
        radius_of_gyration: Sphere::radius_of_gyration(radii.gyration),
        longest_distance,
    };
    Ok(radii::assemble(
        &hydrodynamics,
        &geometry,
        radii,
        conditions,
        policy,
    ))
}

/// Unweighted least-squares line through `(x, y)`, evaluated at `x = 0`.
fn intercept(points: impl Iterator<Item = (f64, f64)> + Clone) -> f64 {
    let n = points.clone().count().max(1) as f64;
    let (mean_x, mean_y) = points
        .clone()
        .fold((0.0, 0.0), |(sx, sy), (x, y)| (sx + x / n, sy + y / n));
    let (covariance, variance) = points.fold((0.0, 0.0), |(c, v), (x, y)| {
        (c + (x - mean_x) * (y - mean_y), v + (x - mean_x).powi(2))
    });
    // A single σ has nothing to extrapolate from.
    let slope = if variance > 0.0 {
        covariance / variance
    } else {
        0.0
    };
    mean_y - slope * mean_x
}
