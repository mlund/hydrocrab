//! HYDROPRO's primary model: which atoms become beads (`docs/re/primary.md`).

use crate::{Bead, Structure};

/// One bead per residue: Cα of amino acids, P of nucleotides (`ATOM` records only).
/// Without `all_alternate_locations`, only blank or first (`A`) alternate locations are kept.
pub fn residue_beads(
    structure: &Structure,
    radius: f64,
    all_alternate_locations: bool,
) -> Vec<Bead> {
    structure
        .atoms
        .iter()
        .filter(|atom| all_alternate_locations || matches!(atom.alternate_location, ' ' | 'A'))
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
