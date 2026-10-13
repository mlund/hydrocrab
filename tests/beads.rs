//! Seam S1: `compute_beads`, the rigid bead-model entry point.

mod common;

use approx::assert_relative_eq;
use common::{CM2_PER_S, oracle_conditions, pdb_beads, printed};
use hydrobeads::{Bead, Conditions, Conventions, Error, Options, compute_beads};
use std::f64::consts::PI;

const BOLTZMANN: f64 = 1.380_649e-23; // J/K, CODATA 2018 exact

const fn water_20c() -> Conditions {
    Conditions {
        temperature: 293.15,
        viscosity: 1.002e-3,
        molar_mass: 14.32,
        specific_volume: 0.702e-3,
        solvent_density: 998.2,
    }
}

#[test]
fn single_sphere_with_volume_correction_obeys_stokes() {
    let radius = 2.0e-9;
    // Off-origin, so the result can't depend on where the sphere sits.
    let sphere = [Bead {
        position: [1.0e-9, -2.0e-9, 0.5e-9],
        radius,
    }];
    let options = Options {
        volume_correction: true,
        ..Options::default()
    };
    let conditions = water_20c();

    let props = compute_beads(&sphere, &conditions, &options).unwrap();

    let kt = BOLTZMANN * conditions.temperature;
    let eta = conditions.viscosity;
    assert_relative_eq!(
        props.translational_diffusion,
        kt / (6.0 * PI * eta * radius),
        max_relative = 1e-10
    );
    assert_relative_eq!(
        props.rotational_diffusion,
        kt / (8.0 * PI * eta * radius.powi(3)),
        max_relative = 1e-10
    );
}

#[test]
fn single_sphere_without_rotational_friction_is_rejected() {
    let sphere = [Bead {
        position: [0.0; 3],
        radius: 2.0e-9,
    }];
    let result = compute_beads(&sphere, &water_20c(), &Options::default());
    assert!(matches!(result, Err(Error::DegenerateRotation)));
}

const LEGACY: Options = Options {
    conventions: Conventions::Hydropro2011,
    volume_correction: false,
};

// Printed to 4 significant figures.
const PRINTED: f64 = 6e-4;

#[test]
fn touching_dimer_matches_original() {
    let case = "oracle/dimer_touching/dimer_touching-res.txt";
    let dimer = pdb_beads("oracle/dimer_touching/model.pdb", 5.0);

    let props = compute_beads(&dimer, &oracle_conditions(), &LEGACY).unwrap();

    let dt = printed(case, "Translational diffusion coefficient") * CM2_PER_S;
    let dr = printed(case, "Rotational diffusion coefficient");
    assert_relative_eq!(props.translational_diffusion, dt, max_relative = PRINTED);
    assert_relative_eq!(props.rotational_diffusion, dr, max_relative = PRINTED);
}

#[test]
fn collinear_beads_are_rejected_by_exact_conventions() {
    let dimer = pdb_beads("oracle/dimer_touching/model.pdb", 5.0);
    let result = compute_beads(&dimer, &oracle_conditions(), &Options::default());
    assert!(matches!(result, Err(Error::DegenerateRotation)));
}

#[test]
fn overlapping_dimer_matches_original() {
    let case = "oracle/dimer_overlapping/dimer_overlapping-res.txt";
    let dimer = pdb_beads("oracle/dimer_overlapping/model.pdb", 5.0);

    let props = compute_beads(&dimer, &oracle_conditions(), &LEGACY).unwrap();

    let dt = printed(case, "Translational diffusion coefficient") * CM2_PER_S;
    assert_relative_eq!(props.translational_diffusion, dt, max_relative = PRINTED);
}

#[test]
fn skew_trimer_centre_of_diffusion_matches_original() {
    let case = "oracle/trimer_skew/trimer_skew-res.txt";
    let trimer = pdb_beads("oracle/trimer_skew/model.pdb", 5.0);

    let props = compute_beads(&trimer, &oracle_conditions(), &LEGACY).unwrap();

    let expected = common::printed_all(case, "Center of diffusion");
    for (got, want) in props.centre_of_diffusion.iter().zip(&expected) {
        assert_relative_eq!(*got, want * common::CM, max_relative = PRINTED);
    }
}

#[test]
fn moving_the_model_moves_only_the_centre_of_diffusion() {
    let trimer = pdb_beads("oracle/trimer_skew/model.pdb", 5.0);
    let shift = [3.0e-9, -1.0e-9, 2.0e-9];
    let moved: Vec<Bead> = trimer
        .iter()
        .map(|b| Bead {
            position: [0, 1, 2].map(|k| b.position[k] + shift[k]),
            ..*b
        })
        .collect();

    let here = compute_beads(&trimer, &oracle_conditions(), &Options::default()).unwrap();
    let there = compute_beads(&moved, &oracle_conditions(), &Options::default()).unwrap();

    assert_relative_eq!(
        here.translational_diffusion,
        there.translational_diffusion,
        max_relative = 1e-10
    );
    assert_relative_eq!(
        here.rotational_diffusion,
        there.rotational_diffusion,
        max_relative = 1e-10
    );
    for ((there, here), shift) in there
        .centre_of_diffusion
        .iter()
        .zip(&here.centre_of_diffusion)
        .zip(&shift)
    {
        assert_relative_eq!(there - here, *shift, max_relative = 1e-8);
    }
}

#[test]
fn skew_trimer_relaxation_times_match_original() {
    let case = "oracle/trimer_skew/trimer_skew-res.txt";
    let trimer = pdb_beads("oracle/trimer_skew/model.pdb", 5.0);

    let props = compute_beads(&trimer, &oracle_conditions(), &LEGACY).unwrap();

    let expected = common::printed_all(case, "Relaxation time");
    assert_eq!(expected.len(), 5);
    for (got, want) in props.relaxation_times.iter().zip(&expected) {
        assert_relative_eq!(*got, *want, max_relative = PRINTED);
    }
    let harmonic = printed(case, "Harmonic mean (correlation) time");
    assert_relative_eq!(
        props.harmonic_mean_relaxation_time,
        harmonic,
        max_relative = PRINTED
    );
}

#[test]
fn skew_trimer_intrinsic_viscosity_matches_original() {
    let case = "oracle/trimer_skew/trimer_skew-res.txt";
    let trimer = pdb_beads("oracle/trimer_skew/model.pdb", 5.0);

    let props = compute_beads(&trimer, &oracle_conditions(), &LEGACY).unwrap();

    let expected = printed(case, "Intrinsic viscosity") * common::CM3_PER_G;
    assert_relative_eq!(props.intrinsic_viscosity, expected, max_relative = PRINTED);
}

#[test]
fn single_sphere_with_volume_correction_obeys_einstein_viscosity() {
    let radius = 2.0e-9;
    let sphere = [Bead {
        position: [0.0; 3],
        radius,
    }];
    let options = Options {
        volume_correction: true,
        ..Options::default()
    };
    let conditions = water_20c();

    let props = compute_beads(&sphere, &conditions, &options).unwrap();

    let avogadro = 6.022_140_76e23;
    let volume = 4.0 / 3.0 * PI * radius.powi(3);
    assert_relative_eq!(
        props.intrinsic_viscosity,
        2.5 * avogadro * volume / conditions.molar_mass,
        max_relative = 1e-8
    );
}

#[test]
fn results_do_not_depend_on_distance_from_origin() {
    let trimer = pdb_beads("oracle/trimer_skew/model.pdb", 5.0);
    let far: Vec<Bead> = trimer
        .iter()
        .map(|b| Bead {
            position: b.position.map(|x| x + 1e-3),
            ..*b
        })
        .collect();

    // 1e-8: shifting nm coordinates by 1 mm already rounds them at ~1e-10.
    let here = compute_beads(&trimer, &oracle_conditions(), &Options::default()).unwrap();
    let there = compute_beads(&far, &oracle_conditions(), &Options::default()).unwrap();

    assert_relative_eq!(
        here.translational_diffusion,
        there.translational_diffusion,
        max_relative = 1e-8
    );
    assert_relative_eq!(
        here.rotational_diffusion,
        there.rotational_diffusion,
        max_relative = 1e-8
    );
    assert_relative_eq!(
        here.intrinsic_viscosity,
        there.intrinsic_viscosity,
        max_relative = 1e-8
    );
}

#[test]
fn invalid_input_is_reported_with_its_cause() {
    let ok = Bead {
        position: [0.0; 3],
        radius: 1e-9,
    };
    let at = |x: f64| Bead {
        position: [x, 0.0, 0.0],
        ..ok
    };
    let conditions = oracle_conditions();
    let run = |beads: &[Bead]| compute_beads(beads, &conditions, &Options::default());

    assert_eq!(run(&[]), Err(Error::EmptyModel));
    assert_eq!(
        run(&[
            ok,
            Bead {
                radius: 0.0,
                ..at(5e-9)
            }
        ]),
        Err(Error::InvalidBead { index: 1 })
    );
    assert_eq!(
        run(&[ok, at(f64::NAN)]),
        Err(Error::InvalidBead { index: 1 })
    );
    assert_eq!(
        run(&[ok, at(3e-9), at(0.0)]),
        Err(Error::CoincidentBeads {
            first: 0,
            second: 2
        })
    );

    let massless = Conditions {
        molar_mass: 0.0,
        ..conditions
    };
    assert_eq!(
        compute_beads(&[ok, at(3e-9)], &massless, &Options::default()),
        Err(Error::InvalidConditions)
    );
}

#[test]
fn touching_dimer_volume_and_gyration_match_original() {
    let case = "oracle/dimer_touching/dimer_touching-res.txt";
    let dimer = pdb_beads("oracle/dimer_touching/model.pdb", 5.0);

    let props = compute_beads(&dimer, &oracle_conditions(), &LEGACY).unwrap();

    assert_relative_eq!(
        props.volume,
        printed(case, "Volume:") * 1e-6,
        max_relative = PRINTED
    );
    assert_relative_eq!(
        props.radius_of_gyration,
        printed(case, "Radius of gyration") * common::CM,
        max_relative = PRINTED
    );
}

#[test]
fn sphere_volume_and_gyration_are_close_to_exact() {
    let radius = 2.0e-9;
    let sphere = [Bead {
        position: [0.0; 3],
        radius,
    }];
    let options = Options {
        volume_correction: true,
        ..Options::default()
    };

    let props = compute_beads(&sphere, &water_20c(), &options).unwrap();

    // Grid estimate with ~4000 points: within 1 %.
    assert_relative_eq!(
        props.volume,
        4.0 / 3.0 * PI * radius.powi(3),
        max_relative = 0.01
    );
    assert_relative_eq!(
        props.radius_of_gyration,
        (0.6_f64).sqrt() * radius,
        max_relative = 0.01
    );
}

#[test]
fn widely_spaced_beads_do_not_exhaust_memory() {
    // Bounding box ~10⁹ times the bead volume: a dense grid over it would not fit.
    let bead = |x: f64, y: f64, z: f64| Bead {
        position: [x, y, z],
        radius: 1e-10,
    };
    let sparse = [
        bead(0.0, 0.0, 0.0),
        bead(1e-7, 0.0, 0.0),
        bead(0.0, 1e-7, 0.0),
        bead(0.0, 0.0, 1e-7),
    ];

    let props = compute_beads(&sparse, &oracle_conditions(), &Options::default()).unwrap();

    let bead_volumes = 4.0 * 4.0 / 3.0 * PI * 1e-30;
    assert_relative_eq!(props.volume, bead_volumes, max_relative = 0.02);
}
