//! Everything that differs between `Conventions`, resolved once so the pipeline has no branches.

use crate::Conventions;

pub struct Policy {
    /// Boltzmann constant (J/K).
    pub boltzmann: f64,
    /// Avogadro constant (1/mol).
    pub avogadro: f64,
    /// Fraction of `tr(Ξrr)` added to rotational friction (`docs/re/quirks.md` #3).
    pub rotation_floor: f64,
    /// Work about the bead centroid, which keeps precision for models far from the origin.
    /// Legacy uses the raw frame because its rotation floor depends on the origin.
    pub centre_on_centroid: bool,
}

impl From<Conventions> for Policy {
    fn from(conventions: Conventions) -> Self {
        match conventions {
            Conventions::Exact => Self {
                boltzmann: 1.380_649e-23,
                avogadro: 6.022_140_76e23,
                rotation_floor: 0.0,
                centre_on_centroid: true,
            },
            Conventions::Hydropro2011 => Self {
                boltzmann: 1.3805e-23,
                avogadro: 6.023e23,
                rotation_floor: 1e-4,
                centre_on_centroid: false,
            },
        }
    }
}
