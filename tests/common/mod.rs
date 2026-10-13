//! Readers for reference output of the original program (`tests/fixtures`).

#![allow(dead_code)] // each test binary uses a different subset
// Test-only: a malformed fixture should fail loudly.
#![allow(clippy::unwrap_used, clippy::panic)]

use hydrobeads::{Bead, Conditions};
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

/// `CA` atoms of a PDB file as beads of one radius (Å).
pub fn pdb_beads(relative: &str, radius_angstrom: f64) -> Vec<Bead> {
    let text = std::fs::read_to_string(fixture(relative)).unwrap();
    text.lines()
        .filter(|l| l.starts_with("ATOM"))
        .map(|l| {
            let coord = |r: std::ops::Range<usize>| l[r].trim().parse::<f64>().unwrap() * ANGSTROM;
            Bead {
                position: [coord(30..38), coord(38..46), coord(46..54)],
                radius: radius_angstrom * ANGSTROM,
            }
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
