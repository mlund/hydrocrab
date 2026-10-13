//! Seam S2 for shell models: `compute` with σ → 0 extrapolation.

mod common;

use common::{CM, CM2_PER_S, CM3_PER_G, oracle_conditions, printed, printed_all};
use hydrobeads::{Conventions, Model, Options, Primary, Properties, SigmaRange, compute};

const LEGACY: Options = Options {
    conventions: Conventions::Hydropro2011,
    volume_correction: false,
};

/// Printed to 4 significant figures.
const PRINTED: f64 = 6e-4;

/// Every scalar of a `*-res.txt` against `props`. `modes` is the tolerance for the individual
/// relaxation times and their radii, which for near-spheres are the original's float noise.
fn assert_matches_original(props: &Properties, case: &str, tolerance: f64, modes: f64) {
    let value = |label| printed(case, label);
    // Collect every mismatch, so one run shows the whole picture.
    let failures = std::cell::RefCell::new(Vec::new());
    let check_within = |got: f64, want: f64, what: &str, tolerance: f64| {
        let error = (got - want) / want;
        if error.abs() >= tolerance {
            failures
                .borrow_mut()
                .push(format!("{what}: {got:.4e} vs {want:.4e} ({error:+.1e})"));
        }
    };
    let check = |got, want, what: &str| check_within(got, want, what, tolerance);
    check(
        props.translational_diffusion,
        value("Translational diffusion coefficient") * CM2_PER_S,
        "Dt",
    );
    check(
        props.radius_of_gyration,
        value("Radius of gyration") * CM,
        "Rg",
    );
    check(props.volume, value("Volume:") * 1e-6, "V");
    check(
        props.rotational_diffusion,
        value("Rotational diffusion coefficient"),
        "Dr",
    );
    for (k, (got, want)) in props
        .relaxation_times
        .iter()
        .zip(printed_all(case, "Relaxation time"))
        .enumerate()
    {
        check_within(*got, want, &format!("tau{}", k + 1), modes);
    }
    check(
        props.harmonic_mean_relaxation_time,
        value("Harmonic mean (correlation) time"),
        "tau_h",
    );
    check(
        props.intrinsic_viscosity,
        value("Intrinsic viscosity") * CM3_PER_G,
        "[eta]",
    );
    check(
        props.sedimentation_coefficient,
        value("Sedimentation coefficient") * 1e-13,
        "s",
    );

    let radii = &props.equivalent_radii;
    check(radii.translation, value("Translational:") * CM, "a_t");
    check(radii.gyration, value("Gyration :") * CM, "a_g");
    check(radii.volume, value("Volume :") * CM, "a_v");
    for (k, (got, want)) in radii
        .rotation
        .iter()
        .zip(printed_all(case, "Rotation ("))
        .enumerate()
    {
        check_within(*got, want * CM, &format!("a_r{}", k + 1), modes);
    }
    check(radii.rotation_harmonic, value("Rotation (h):") * CM, "a_rh");
    check(
        radii.intrinsic_viscosity,
        printed_all(case, "Intrinsic viscosity")[1] * CM,
        "a_eta",
    );
    let failures = failures.into_inner();
    assert!(failures.is_empty(), "{case}:\n{}", failures.join("\n"));
}

#[test]
fn sphere_shell_matches_original() {
    let model = Model::shell(
        Primary::Residues,
        10.0e-10,
        SigmaRange::Linear {
            count: 3,
            min: 1.0e-10,
            max: 2.0e-10,
        },
    );
    let structure = common::structure("oracle/sphere_shell/model.pdb");

    let props = compute(&structure, &model, &oracle_conditions(), &LEGACY).unwrap();

    // A sphere's five modes are degenerate: their spread is single-precision noise.
    assert_matches_original(
        &props,
        "oracle/sphere_shell/sphere_shell-res.txt",
        PRINTED,
        5e-3,
    );
}

#[test]
fn lysozyme_residue_shell_matches_original() {
    let model = Model::shell(Primary::Residues, 4.8e-10, SigmaRange::Auto);
    let conditions = hydrobeads::Conditions {
        temperature: 293.15,
        viscosity: 1.0e-3,
        molar_mass: 14.32,
        specific_volume: 0.702e-3,
        solvent_density: 1000.0,
    };

    let props = compute(&common::structure("6lyz.pdb"), &model, &conditions, &LEGACY).unwrap();

    assert_matches_original(&props, "lysozyme48-2-res.txt", PRINTED, PRINTED);
}

#[test]
fn igm_residue_shell_matches_original() {
    let model = Model::shell(Primary::Residues, 4.8e-10, SigmaRange::Auto);

    let props = compute(
        &common::structure("2rcj.pdb"),
        &model,
        &common::water_20c(950_000.0, 0.72),
        &LEGACY,
    )
    .unwrap();

    // Same σ and shell sizes as the original, and D_t and [η] match to print precision. The
    // original sums rotational friction in single precision about a box corner ~300 Å from
    // this long molecule, so its rotation is good to only ~3e-3 (quirks #14).
    assert_matches_original(&props, "IgM48-2-res.txt", 3e-3, 3e-3);
}

#[test]
fn lysozyme_atomic_shell_matches_original() {
    let model = Model::shell(
        Primary::Atoms,
        2.9e-10,
        SigmaRange::Linear {
            count: 6,
            min: 1.0e-10,
            max: 2.0e-10,
        },
    );

    let props = compute(
        &common::structure("6lyz.pdb"),
        &model,
        &common::water_20c(14_320.0, 0.702),
        &LEGACY,
    )
    .unwrap();

    assert_matches_original(&props, "lysozyme29-1-res.txt", PRINTED, PRINTED);
}

#[test]
fn unusable_sigmas_are_errors_not_crashes() {
    let structure = common::structure("oracle/sphere_shell/model.pdb"); // one residue
    let conditions = oracle_conditions();
    let run = |sigma| {
        compute(
            &structure,
            &Model::shell(Primary::Residues, 10.0e-10, sigma),
            &conditions,
            &Options::default(),
        )
    };

    assert!(run(SigmaRange::Auto).is_ok(), "single bead, automatic σ");
    let too_large = SigmaRange::Linear {
        count: 2,
        min: 20.0e-10,
        max: 30.0e-10,
    };
    assert_eq!(run(too_large), Err(hydrobeads::Error::EmptyShell));
    let too_small = SigmaRange::Linear {
        count: 2,
        min: 1.0e-14,
        max: 2.0e-14,
    };
    assert_eq!(run(too_small), Err(hydrobeads::Error::OutOfMemory));
}
