// SPDX-License-Identifier: MIT OR Apache-2.0

//! What `Conventions::Exact` fixes relative to `Hydropro2011` (`docs/re/quirks.md`).

mod common;

use approx::assert_relative_eq;
use common::{BOLTZMANN, EXACT, LEGACY, oracle_conditions, water_20c};
use hydrocrab::{Model, Options, Primary, Properties, SigmaRange, compute};
use std::f64::consts::PI;
use std::sync::OnceLock;

/// The oracle's shell sphere: one residue bead of this radius at the origin.
const SPHERE_RADIUS: f64 = 10.0e-10;

/// Shell sphere with automatic σ (six shells of ~300–1900 minibeads), computed once.
#[allow(clippy::unwrap_used)] // test helper: failure is a failed test
fn sphere_shell(options: &Options) -> &'static Properties {
    static EXACT_SPHERE: OnceLock<Properties> = OnceLock::new();
    static LEGACY_SPHERE: OnceLock<Properties> = OnceLock::new();
    let cell = if *options == EXACT {
        &EXACT_SPHERE
    } else {
        &LEGACY_SPHERE
    };
    cell.get_or_init(|| {
        let model = Model::shell(Primary::Residues, SPHERE_RADIUS, SigmaRange::Auto);
        let sphere = common::structure("oracle/sphere_shell/model.pdb");
        compute(&sphere, &model, &oracle_conditions(), options).unwrap()
    })
}

#[test]
fn extrapolated_shell_sphere_is_self_consistent_and_close_to_stokes() {
    let (exact, legacy) = (sphere_shell(&EXACT), sphere_shell(&LEGACY));

    let (a, c) = (SPHERE_RADIUS, oracle_conditions());
    let kt = BOLTZMANN * c.temperature;
    let stokes_rotation = kt / (8.0 * PI * c.viscosity * a.powi(3));
    assert_relative_eq!(
        exact.translational_diffusion,
        kt / (6.0 * PI * c.viscosity * a),
        max_relative = 0.01
    );
    assert_relative_eq!(
        exact.equivalent_radii.rotation_harmonic,
        a,
        max_relative = 0.01
    );
    // Quirk #4: legacy takes D_r from the finest shell (0.2 % off Stokes here); exact
    // extrapolates it like everything else (0.9 % off): not more accurate, but consistent.
    assert_relative_eq!(
        exact.rotational_diffusion,
        stokes_rotation,
        max_relative = 0.015
    );
    assert_relative_eq!(
        legacy.rotational_diffusion,
        stokes_rotation,
        max_relative = 0.005
    );
    // Quirks #4, #5: for a sphere τ_h = 1/(6 D_r). Legacy's D_r and τ_h disagree.
    let consistency =
        |p: &Properties| 6.0 * p.rotational_diffusion * p.harmonic_mean_relaxation_time;
    assert_relative_eq!(consistency(exact), 1.0, max_relative = 0.005);
    assert!((consistency(legacy) - 1.0).abs() > 0.02);
}

#[test]
fn shell_centre_of_diffusion_is_in_the_input_frame() {
    // Quirk #13: the sphere sits at the origin; the original reports ~10 Å, its shifted frame.
    let distance = |c: [f64; 3]| c.iter().map(|x| x * x).sum::<f64>().sqrt();
    let exact = sphere_shell(&EXACT).centre_of_diffusion;
    assert!(distance(exact) < 0.5e-10, "{exact:?}");
    assert!(distance(sphere_shell(&LEGACY).centre_of_diffusion) > 9.0e-10);
}

#[test]
fn a_single_bead_spans_its_diameter() {
    // Quirk #15: the original prints 0 when there is no pair of beads.
    assert_relative_eq!(
        sphere_shell(&EXACT).longest_distance,
        2.0 * SPHERE_RADIUS,
        max_relative = 1e-12
    );
    assert_eq!(sphere_shell(&LEGACY).longest_distance, 0.0);
}

#[test]
fn repeated_calls_give_the_same_result() {
    let trimer = common::pdb_beads("oracle/trimer_skew/model.pdb", 5.0);
    let run = || hydrocrab::compute_beads(&trimer, &oracle_conditions(), &EXACT).unwrap();
    let (first, second) = (run(), run());
    // Not bitwise: parallel reductions may split differently between runs.
    assert_relative_eq!(
        first.translational_diffusion,
        second.translational_diffusion,
        max_relative = 1e-12
    );
    assert_relative_eq!(
        first.intrinsic_viscosity,
        second.intrinsic_viscosity,
        max_relative = 1e-12
    );
}

#[test]
fn legacy_constants_are_hydropro_s() {
    // Quirk #2. s/D_t = M(1 − v̄ρ)/RT and [η] ∝ N_A, independent of everything else.
    let trimer = common::pdb_beads("oracle/trimer_skew/model.pdb", 5.0);
    let run = |options| hydrocrab::compute_beads(&trimer, &oracle_conditions(), options).unwrap();
    let (exact, legacy) = (run(&EXACT), run(&LEGACY));

    let s_per_dt = |p: &Properties| p.sedimentation_coefficient / p.translational_diffusion;
    let exact_gas_constant = BOLTZMANN * 6.022_140_76e23;
    assert_relative_eq!(
        s_per_dt(&legacy) / s_per_dt(&exact),
        exact_gas_constant / 8.314_751,
        max_relative = 1e-12
    );
    assert_relative_eq!(
        legacy.intrinsic_viscosity / exact.intrinsic_viscosity,
        6.023e23 / 6.022_140_76e23,
        max_relative = 1e-9
    );
}

#[test]
fn legacy_cube_root_inflates_radii_by_the_predicted_amount() {
    // Quirk #1. A rotation radius has a³ ∝ kTτ, which doesn't depend on k, so the
    // conventions differ only in the cube root: HYDROPRO's (a³ in cm³)^0.333 = a_cm^0.999,
    // i.e. a factor a_cm^−0.001 (≈ 1.016 for a 2 nm protein) over the true radius.
    let model = Model::beads(Primary::Residues, 6.1e-10);
    let lysozyme = common::structure("6lyz.pdb");
    let conditions = water_20c(14_320.0, 0.702);
    let exact = compute(&lysozyme, &model, &conditions, &EXACT).unwrap();
    let legacy = compute(&lysozyme, &model, &conditions, &LEGACY).unwrap();

    for (e, l) in exact
        .equivalent_radii
        .rotation
        .iter()
        .zip(&legacy.equivalent_radii.rotation)
    {
        let predicted = (e * 100.0).powf(-0.001);
        // 5e-4 for HYDROPRO's rotation floor, 10⁻⁴ of tr(Ξrr) about the PDB origin, which
        // exceeds 10⁻⁴ of the intrinsic friction for a molecule away from the origin.
        assert_relative_eq!(l / e, predicted, max_relative = 5e-4);
    }
    // No cube root in the translation radius: the conventions agree.
    assert_relative_eq!(
        legacy.equivalent_radii.translation,
        exact.equivalent_radii.translation,
        max_relative = 1e-4
    );
}
