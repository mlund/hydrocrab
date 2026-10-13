//! Seam S2: `compute`, from a PDB structure and a HYDROPRO model.

mod common;

use approx::assert_relative_eq;
use common::{CM, CM2_PER_S, CM3_PER_G, printed, printed_all};
use hydrobeads::{
    Conditions, Conventions, Model, Options, Primary, Properties, Structure, compute,
};
use std::sync::OnceLock;

const LEGACY: Options = Options {
    conventions: Conventions::Hydropro2011,
    volume_correction: false,
};

/// Printed to 4 significant figures.
const PRINTED: f64 = 6e-4;

/// `hydropro.dat` conditions for the lysozyme examples: 20 °C, 0.01 P, 14320 Da.
const LYSOZYME: Conditions = Conditions {
    temperature: 293.15,
    viscosity: 1.0e-3,
    molar_mass: 14.32,
    specific_volume: 0.702e-3,
    solvent_density: 1000.0,
};

/// Mode 4 lysozyme, computed once for all tests that check it.
#[allow(clippy::unwrap_used)] // test helper: failure is a failed test
fn lysozyme_residue_beads() -> &'static Properties {
    static PROPERTIES: OnceLock<Properties> = OnceLock::new();
    PROPERTIES.get_or_init(|| {
        let model = Model::beads(Primary::Residues, 6.1e-10);
        compute(&common::structure("6lyz.pdb"), &model, &LYSOZYME, &LEGACY).unwrap()
    })
}

#[test]
fn lysozyme_residue_beads_match_original() {
    let case = "lysozyme61-4-res.txt";
    let props = lysozyme_residue_beads();

    let value = |label| printed(case, label);
    assert_relative_eq!(
        props.translational_diffusion,
        value("Translational diffusion coefficient") * CM2_PER_S,
        max_relative = PRINTED
    );
    assert_relative_eq!(
        props.rotational_diffusion,
        value("Rotational diffusion coefficient"),
        max_relative = PRINTED
    );
    for (got, want) in props
        .relaxation_times
        .iter()
        .zip(printed_all(case, "Relaxation time"))
    {
        assert_relative_eq!(*got, want, max_relative = PRINTED);
    }
    assert_relative_eq!(
        props.harmonic_mean_relaxation_time,
        value("Harmonic mean (correlation) time"),
        max_relative = PRINTED
    );
    assert_relative_eq!(
        props.intrinsic_viscosity,
        value("Intrinsic viscosity") * CM3_PER_G,
        max_relative = PRINTED
    );

    // Components near zero carry the original's single-precision noise, so compare as a vector.
    let expected: Vec<f64> = printed_all(case, "Center of diffusion")
        .iter()
        .map(|x| x * CM)
        .collect();
    let error: f64 = props
        .centre_of_diffusion
        .iter()
        .zip(&expected)
        .map(|(g, w)| (g - w).powi(2))
        .sum();
    let size: f64 = expected.iter().map(|w| w * w).sum();
    assert!(
        error.sqrt() < PRINTED * size.sqrt(),
        "{:?} vs {expected:?}",
        props.centre_of_diffusion
    );
}

#[test]
fn lysozyme_sedimentation_and_equivalent_radii_match_original() {
    let case = "lysozyme61-4-res.txt";
    let props = lysozyme_residue_beads();

    let svedberg = 1e-13;
    let value = |label| printed(case, label);
    assert_relative_eq!(
        props.sedimentation_coefficient,
        value("Sedimentation coefficient") * svedberg,
        max_relative = PRINTED
    );
    assert_relative_eq!(
        props.longest_distance,
        value("Longest distance :") * CM,
        max_relative = PRINTED
    );

    let radii = &props.equivalent_radii;
    assert_relative_eq!(
        radii.translation,
        value("Translational:") * CM,
        max_relative = PRINTED
    );
    for (got, want) in radii.rotation.iter().zip(printed_all(case, "Rotation (")) {
        assert_relative_eq!(*got, want * CM, max_relative = PRINTED);
    }
    assert_relative_eq!(
        radii.rotation_harmonic,
        value("Rotation (h):") * CM,
        max_relative = PRINTED
    );
    // Second "Intrinsic viscosity" line: the first is [η] itself.
    let viscosity_radius = printed_all(case, "Intrinsic viscosity")[1];
    assert_relative_eq!(
        radii.intrinsic_viscosity,
        viscosity_radius * CM,
        max_relative = PRINTED
    );
}

#[test]
fn lysozyme_volume_and_gyration_match_original() {
    let case = "lysozyme61-4-res.txt";
    let props = lysozyme_residue_beads();

    let cm3 = 1e-6;
    assert_relative_eq!(
        props.radius_of_gyration,
        printed(case, "Radius of gyration") * CM,
        max_relative = PRINTED
    );
    assert_relative_eq!(
        props.volume,
        printed(case, "Volume:") * cm3,
        max_relative = PRINTED
    );
    let radii = &props.equivalent_radii;
    assert_relative_eq!(
        radii.gyration,
        printed(case, "Gyration :") * CM,
        max_relative = PRINTED
    );
    assert_relative_eq!(
        radii.volume,
        printed(case, "Volume :") * CM,
        max_relative = PRINTED
    );
}

#[test]
fn model_radius_must_be_positive() {
    let model = Model::beads(Primary::Residues, 0.0);
    let result = compute(
        &common::structure("6lyz.pdb"),
        &model,
        &LYSOZYME,
        &Options::default(),
    );
    assert_eq!(result, Err(hydrobeads::Error::InvalidModel));
}

#[test]
fn only_the_first_alternate_location_becomes_a_bead() {
    let pdb = "\
ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C
ATOM      2  CA AGLY A   2       6.000   0.000   0.000  0.50  0.00           C
ATOM      3  CA BGLY A   2       6.300   0.000   0.000  0.50  0.00           C
ATOM      4  CA  SER A   3       6.000   6.000   0.000  1.00  0.00           C
";
    let structure = Structure::from_pdb(pdb).unwrap();
    let model = Model::beads(Primary::Residues, 3.0e-10);
    let first_only = Structure::from_pdb(&pdb.replace(
        "ATOM      3  CA BGLY A   2       6.300   0.000   0.000  0.50  0.00           C\n",
        "",
    ))
    .unwrap();

    let exact = compute(&structure, &model, &LYSOZYME, &Options::default()).unwrap();
    let expected = compute(&first_only, &model, &LYSOZYME, &Options::default()).unwrap();

    assert_eq!(
        exact.translational_diffusion,
        expected.translational_diffusion
    );
}

#[test]
#[ignore = "slow: 4998 beads, ~7 s and 1.8 GB; run with --include-ignored"]
fn urease_residue_beads_match_original() {
    let case = "Urease61-4-res.txt";
    let model = Model::beads(Primary::Residues, 6.1e-10);

    let props = compute(
        &common::structure("3la4.pdb"),
        &model,
        &common::water_20c(480_000.0, 0.73),
        &LEGACY,
    )
    .unwrap();

    let value = |label| printed(case, label);
    assert_relative_eq!(
        props.translational_diffusion,
        value("Translational diffusion coefficient") * CM2_PER_S,
        max_relative = PRINTED
    );
    assert_relative_eq!(
        props.rotational_diffusion,
        value("Rotational diffusion coefficient"),
        max_relative = PRINTED
    );
    assert_relative_eq!(
        props.harmonic_mean_relaxation_time,
        value("Harmonic mean (correlation) time"),
        max_relative = PRINTED
    );
    assert_relative_eq!(
        props.intrinsic_viscosity,
        value("Intrinsic viscosity") * CM3_PER_G,
        max_relative = PRINTED
    );
    assert_relative_eq!(
        props.radius_of_gyration,
        value("Radius of gyration") * CM,
        max_relative = PRINTED
    );
    assert_relative_eq!(
        props.volume,
        value("Volume:") * 1e-6,
        max_relative = PRINTED
    );
}

#[test]
fn exact_atom_selection_drops_named_hydrogens_and_any_water() {
    // HG21 (hydrogen, name from column 13), HG (mercury), WAT water as ATOM.
    let pdb = "\
ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00
ATOM      2 HG21 THR A   2       1.000   0.000   0.000  1.00  0.00
HETATM    3 HG    HG A   3       0.000   4.000   0.000  1.00  0.00
ATOM      4  OW  WAT W   4       9.000   9.000   9.000  1.00  0.00
ATOM      5  CB  ALA A   1       0.000   0.000   3.000  1.00  0.00
";
    let model = Model::beads(Primary::Atoms, 2.0e-10);
    let structure = Structure::from_pdb(pdb).unwrap();
    let kept = Structure::from_pdb(
        &pdb.lines()
            .filter(|l| l.contains(" CA ") || l.contains(" CB ") || l.contains("HG    HG"))
            .map(|l| format!("{l}\n"))
            .collect::<String>(),
    )
    .unwrap();

    let exact = compute(&structure, &model, &LYSOZYME, &Options::default()).unwrap();
    let expected = compute(&kept, &model, &LYSOZYME, &Options::default()).unwrap();

    assert_eq!(
        exact.translational_diffusion,
        expected.translational_diffusion
    );
}
