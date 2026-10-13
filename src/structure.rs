// SPDX-License-Identifier: MIT OR Apache-2.0

//! Atomic structure and HYDROPRO's choice of primary elements (`docs/re/primary.md`).

use crate::Error;

const ANGSTROM: f64 = 1e-10;

/// Atoms of a macromolecule.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Structure {
    /// In file order; all `MODEL`s of a PDB file together.
    pub atoms: Vec<Atom>,
}

/// One atom record; enough to choose primary beads.
#[non_exhaustive]
#[derive(Clone, Debug, PartialEq)]
pub struct Atom {
    /// Position (m).
    pub position: [f64; 3],
    /// PDB atom-name field, columns 13–16 unchanged (alignment encodes the element).
    pub name: String,
    /// Residue name, e.g. `ALA` or `HOH`; identifies water.
    pub residue_name: String,
    /// `HETATM` rather than `ATOM` record.
    pub hetero: bool,
    /// PDB altLoc, column 17; blank if the atom has a single position.
    pub alternate_location: char,
    /// Element symbol, columns 77–78; empty if absent or not alphabetic (old-format files
    /// put serial numbers there).
    pub element: String,
}

impl Atom {
    /// `name` is the PDB atom-name field, columns 13–16 (e.g. `" CA "`).
    pub fn new(position: [f64; 3], name: &str, residue_name: &str, hetero: bool) -> Self {
        Self {
            position,
            name: name.to_string(),
            residue_name: residue_name.to_string(),
            hetero,
            alternate_location: ' ',
            element: String::new(),
        }
    }
}

impl Structure {
    /// Reads `ATOM` and `HETATM` records; everything else is ignored. All `MODEL`s are read, as
    /// biological-assembly files need; pass one model of an NMR ensemble.
    ///
    /// # Errors
    ///
    /// [`Error::Pdb`] for an atom record too short or without numeric coordinates.
    pub fn from_pdb(text: &str) -> Result<Self, Error> {
        let atoms = text
            .lines()
            .enumerate()
            .filter(|(_, line)| line.starts_with("ATOM  ") || line.starts_with("HETATM"))
            .map(|(index, line)| parse_atom(line).ok_or(Error::Pdb { line: index + 1 }))
            .collect::<Result<_, _>>()?;
        Ok(Self { atoms })
    }
}

fn parse_atom(line: &str) -> Option<Atom> {
    let coordinate = |columns: std::ops::Range<usize>| -> Option<f64> {
        line.get(columns)?
            .trim()
            .parse::<f64>()
            .ok()
            .map(|x| x * ANGSTROM)
    };
    Some(Atom {
        position: [
            coordinate(30..38)?,
            coordinate(38..46)?,
            coordinate(46..54)?,
        ],
        name: line.get(12..16)?.to_string(),
        residue_name: line.get(17..20)?.trim().to_string(),
        hetero: line.starts_with("HETATM"),
        alternate_location: line.get(16..17)?.chars().next().unwrap_or(' '),
        element: line
            .get(76..)
            .map(|tail| tail.get(..2).unwrap_or(tail).trim())
            .filter(|e| !e.is_empty() && e.chars().all(|c| c.is_ascii_alphabetic()))
            .unwrap_or_default()
            .to_string(),
    })
}
