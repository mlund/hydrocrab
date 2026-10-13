//! Everything that differs between `Conventions`, resolved once so the pipeline has no branches.

use crate::Conventions;
use crate::geometry::Grid;

pub struct Policy {
    /// Boltzmann constant (J/K).
    pub boltzmann: f64,
    /// Avogadro constant (1/mol).
    pub avogadro: f64,
    /// Molar gas constant (J/(mol K)); HYDROPRO's is not `k N_A` of its own constants.
    pub gas_constant: f64,
    /// Fraction of `tr(Ξrr)` added to rotational friction (`docs/re/quirks.md` #3).
    pub rotation_floor: f64,
    /// Work about the bead centroid, which keeps precision for models far from the origin.
    /// Legacy uses the raw frame because its rotation floor depends on the origin.
    pub centre_on_centroid: bool,
    /// Radius from a volume (m³ → m). HYDROPRO's `x^0.333` (quirk #1) is not scale invariant,
    /// so it has to act on the CGS value it saw.
    pub cube_root: fn(f64) -> f64,
    /// Rotational harmonic radius as the radius of `τ_h` (exact) or the harmonic mean of the
    /// five rotational radii (HYDROPRO, quirk #5).
    pub harmonic_radius_of_mean_time: bool,
    /// Grid for the volume and radius of gyration of bead models (`docs/re/volume_rg.md`).
    pub volume_grid: Grid,
    /// Keep every alternate location of an atom; HYDROPRO does, giving duplicate beads.
    pub all_alternate_locations: bool,
}

const BOLTZMANN: f64 = 1.380_649e-23;
const AVOGADRO: f64 = 6.022_140_76e23;

impl From<Conventions> for Policy {
    fn from(conventions: Conventions) -> Self {
        match conventions {
            Conventions::Exact => Self {
                boltzmann: BOLTZMANN,
                avogadro: AVOGADRO,
                gas_constant: BOLTZMANN * AVOGADRO,
                rotation_floor: 0.0,
                centre_on_centroid: true,
                cube_root: f64::cbrt,
                harmonic_radius_of_mean_time: true,
                volume_grid: Grid::CellCentres,
                all_alternate_locations: false,
            },
            Conventions::Hydropro2011 => Self {
                boltzmann: 1.3805e-23,
                avogadro: 6.023e23,
                gas_constant: 8.314_751,
                rotation_floor: 1e-4,
                centre_on_centroid: false,
                cube_root: |cubic_metres| (cubic_metres * 1e6).powf(0.333) * 1e-2,
                harmonic_radius_of_mean_time: false,
                volume_grid: Grid::Hydropro2011,
                all_alternate_locations: true,
            },
        }
    }
}
