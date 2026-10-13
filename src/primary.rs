// SPDX-License-Identifier: MIT OR Apache-2.0

//! HYDROPRO's primary model: which atoms become beads (`docs/re/primary.md`).

use crate::constants::Policy;
use crate::structure::Atom;
use crate::{Bead, Structure};

/// One bead per residue: Cα of amino acids, P of nucleotides (`ATOM` records only).
pub fn residue_beads(structure: &Structure, radius: f64, policy: &Policy) -> Vec<Bead> {
    structure
        .atoms
        .iter()
        .filter(|atom| keep_location(atom, policy))
        .filter(|atom| !atom.hetero && is_residue_centre(&atom.name))
        .map(|atom| Bead {
            position: atom.position,
            radius,
        })
        .collect()
}

/// Columns 14–15 `CA`, or column 14 `P`: excludes calcium (`CA` from column 13).
fn is_residue_centre(name: &str) -> bool {
    name.get(1..3) == Some("CA") || name.get(1..2) == Some("P")
}

/// One bead per non-hydrogen atom, solvent excluded.
pub fn atomic_beads(structure: &Structure, radius: f64, policy: &Policy) -> Vec<Bead> {
    structure
        .atoms
        .iter()
        .filter(|atom| keep_location(atom, policy))
        .filter(|atom| !is_water(atom, policy.legacy_atom_selection))
        .filter(|atom| !is_hydrogen(atom, policy.legacy_atom_selection))
        .map(|atom| Bead {
            position: atom.position,
            radius,
        })
        .collect()
}

/// HYDROPRO checks only column 14 for `H` (quirk #9). Otherwise the element column decides
/// when present; without it, four-character names starting `H` in column 13 (`HG21`) count
/// too, while two-letter elements there (`HG`, mercury) don't.
fn is_hydrogen(atom: &Atom, legacy: bool) -> bool {
    let column_14 = atom.name.get(1..2) == Some("H");
    if legacy {
        return column_14;
    }
    if !atom.element.is_empty() {
        return matches!(atom.element.as_str(), "H" | "D");
    }
    column_14 || (atom.name.starts_with('H') && atom.name.trim().len() == 4)
}

/// HYDROPRO drops only `HETATM` records of residue `HOH`.
fn is_water(atom: &Atom, legacy: bool) -> bool {
    if legacy {
        atom.hetero && atom.residue_name == "HOH"
    } else {
        matches!(
            atom.residue_name.as_str(),
            "HOH" | "WAT" | "H2O" | "DOD" | "SOL" | "TIP" | "TIP3" | "SPC"
        )
    }
}

/// Blank or first (`A`) alternate location, unless the policy keeps all.
const fn keep_location(atom: &Atom, policy: &Policy) -> bool {
    policy.all_alternate_locations || matches!(atom.alternate_location, ' ' | 'A')
}
