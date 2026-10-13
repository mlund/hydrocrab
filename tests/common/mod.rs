// SPDX-License-Identifier: MIT OR Apache-2.0

//! Readers for reference output of the original program (`tests/fixtures`).

#![allow(dead_code)] // each test binary uses a different subset
// Test-only: a malformed fixture should fail loudly.
#![allow(clippy::unwrap_used, clippy::panic)]

use hydrocrab::{Bead, Conditions};
use std::path::PathBuf;

const ANGSTROM: f64 = 1e-10;

pub fn fixture(relative: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(relative)
}

/// Solution conditions shared by all synthetic oracle cases (`scripts/oracle/make_cases.py`).
pub const fn oracle_conditions() -> Conditions {
    Conditions {
        temperature: 293.15,
        viscosity: 1.0e-3,
        molar_mass: 10.0,
        specific_volume: 0.73e-3,
        solvent_density: 1000.0,
    }
}

/// Every atom of a PDB file as a bead of one radius (Å).
pub fn pdb_beads(relative: &str, radius_angstrom: f64) -> Vec<Bead> {
    structure(relative)
        .atoms
        .iter()
        .map(|atom| Bead {
            position: atom.position,
            radius: radius_angstrom * ANGSTROM,
        })
        .collect()
}

/// First number printed after `label:` in a `*-res.txt`, in the file's CGS unit.
pub fn printed(relative: &str, label: &str) -> f64 {
    *printed_all(relative, label)
        .first()
        .unwrap_or_else(|| panic!("no {label} in {relative}"))
}

/// Every number printed after `label:`, in file order.
pub fn printed_all(relative: &str, label: &str) -> Vec<f64> {
    let text = std::fs::read_to_string(fixture(relative)).unwrap();
    text.lines()
        .filter(|l| l.trim_start().starts_with(label))
        .map(|l| {
            l.split_once(':')
                .unwrap()
                .1
                .split_whitespace()
                .next()
                .unwrap()
                .parse()
                .unwrap()
        })
        .collect()
}

/// CGS → SI factors for printed values.
pub const CM: f64 = 1e-2;
pub const CM2_PER_S: f64 = 1e-4;
pub const CM3_PER_G: f64 = 1e-3;

pub fn structure(relative: &str) -> hydrocrab::Structure {
    hydrocrab::Structure::from_pdb(&std::fs::read_to_string(fixture(relative)).unwrap()).unwrap()
}

/// 20 °C water (0.01 P) and density 1 g/cm³, as in all of HYDROPRO's examples.
pub const fn water_20c(molar_mass_dalton: f64, specific_volume_cm3_per_g: f64) -> Conditions {
    Conditions {
        temperature: 293.15,
        viscosity: 1.0e-3,
        molar_mass: molar_mass_dalton * 1e-3,
        specific_volume: specific_volume_cm3_per_g * 1e-3,
        solvent_density: 1000.0,
    }
}

/// J/K, CODATA 2018 exact.
pub const BOLTZMANN: f64 = 1.380_649e-23;

pub const EXACT: hydrocrab::Options = hydrocrab::Options {
    conventions: hydrocrab::Conventions::Exact,
    volume_correction: false,
};
pub const LEGACY: hydrocrab::Options = hydrocrab::Options {
    conventions: hydrocrab::Conventions::Hydropro2011,
    volume_correction: false,
};
