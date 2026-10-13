//! Hydrodynamic properties of rigid macromolecules from bead and shell models.
//!
//! Clean-room reimplementation of the HYDROPRO 10 method (Ortega, Amorós and
//! García de la Torre, Biophys. J. 101:892, 2011). Algorithms follow the specs
//! in `docs/re/`. All quantities are SI.

mod constants;
mod diffusion;
mod extrapolation;
mod friction;
mod geometry;
mod hydrodynamics;
mod mobility;
mod primary;
mod radii;
mod shell;
mod structure;
mod viscosity;

use nalgebra::Vector3;

pub use structure::{Atom, Structure};

/// A rigid sphere of the hydrodynamic model.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bead {
    /// Centre (m).
    pub position: [f64; 3],
    /// Hydrodynamic radius (m).
    pub radius: f64,
}

impl Bead {
    fn centre(&self) -> Vector3<f64> {
        Vector3::from(self.position)
    }

    fn volume(&self) -> f64 {
        4.0 / 3.0 * std::f64::consts::PI * self.radius.powi(3)
    }
}

/// Solution conditions.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Conditions {
    /// Absolute temperature (K).
    pub temperature: f64,
    /// Solvent viscosity (Pa·s).
    pub viscosity: f64,
    /// Solute molar mass (kg/mol).
    pub molar_mass: f64,
    /// Solute partial specific volume (m³/kg).
    pub specific_volume: f64,
    /// Solvent density (kg/m³).
    pub solvent_density: f64,
}

/// Numerical conventions.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Conventions {
    /// Exact arithmetic and CODATA 2018 constants.
    #[default]
    Exact,
    /// Reproduce HYDROPRO 10 (2011) output, including its approximations (`docs/re/quirks.md`).
    Hydropro2011,
}

/// How a structure becomes a hydrodynamic model. HYDROPRO's calculation types are
/// atoms/residues × shell/beads: 1 = atomic shell, 2 = residue shell, 4 = residue beads.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Model {
    pub primary: Primary,
    /// Radius of every primary bead (m); HYDROPRO's AER, e.g. 2.9, 4.8 or 6.1 Å for types 1, 2, 4.
    pub radius: f64,
    pub representation: Representation,
}

impl Model {
    pub const fn beads(primary: Primary, radius: f64) -> Self {
        Self {
            primary,
            radius,
            representation: Representation::Beads,
        }
    }

    pub const fn shell(primary: Primary, radius: f64, sigma: SigmaRange) -> Self {
        Self {
            primary,
            radius,
            representation: Representation::Shell(sigma),
        }
    }
}

/// Which atoms become primary beads.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Primary {
    /// Cα of amino acids, P of nucleotides.
    Residues,
    /// Every non-hydrogen atom except water.
    Atoms,
}

/// How primary beads enter the hydrodynamics.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Representation {
    /// Directly, overlapping beads included.
    Beads,
    /// As shells of minibeads of radius σ around their union, extrapolated to σ → 0.
    Shell(SigmaRange),
}

/// Minibead radii σ for shell models.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SigmaRange {
    /// Six values chosen from shell sizes of about 300 and 1900 minibeads.
    Auto,
    /// `count` evenly spaced values in `[min, max]` (m).
    Linear { count: usize, min: f64, max: f64 },
}

/// Calculation options; the default reproduces the published method with exact arithmetic.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Options {
    pub conventions: Conventions,
    /// Add the model volume's own contribution, `6ηV` to rotational friction and `2.5V` to
    /// `[η]M/N_A` (HYDRO++). Needed for one bead or collinear beads; makes a sphere exact.
    /// Off in HYDROPRO, whose recommended radii were calibrated without it. `V` sums bead
    /// volumes, so it overcounts overlap.
    pub volume_correction: bool,
}

/// Solution properties of a rigid particle.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Properties {
    /// Translational diffusion coefficient (m²/s).
    pub translational_diffusion: f64,
    /// Rotational diffusion coefficient, mean of the rotational tensor eigenvalues (1/s).
    pub rotational_diffusion: f64,
    /// Point where translation–rotation coupling is symmetric (m), in the input frame.
    pub centre_of_diffusion: [f64; 3],
    /// Rotational relaxation times τ₁…τ₅ (s), longest first.
    pub relaxation_times: [f64; 5],
    /// Harmonic mean of τ₁…τ₅ (s); the correlation time measured by e.g. fluorescence.
    pub harmonic_mean_relaxation_time: f64,
    /// Intrinsic viscosity (m³/kg).
    pub intrinsic_viscosity: f64,
    /// Sedimentation coefficient (s; 1 Svedberg = 10⁻¹³ s).
    pub sedimentation_coefficient: f64,
    /// Largest extent of the model, bead surfaces included (m).
    pub longest_distance: f64,
    /// Radius of gyration of the model volume (m).
    pub radius_of_gyration: f64,
    /// Volume of the union of beads (m³).
    pub volume: f64,
    pub equivalent_radii: EquivalentRadii,
}

/// Radius of the sphere with the same value of each property (m).
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EquivalentRadii {
    pub translation: f64,
    pub gyration: f64,
    pub volume: f64,
    /// From each relaxation time τ₁…τ₅.
    pub rotation: [f64; 5],
    pub rotation_harmonic: f64,
    pub intrinsic_viscosity: f64,
    /// Half the longest distance.
    pub longest_distance: f64,
}

#[non_exhaustive]
#[derive(Debug, thiserror::Error, PartialEq, Eq)]
pub enum Error {
    #[error("malformed PDB record on line {line}")]
    Pdb { line: usize },
    #[error("no beads")]
    EmptyModel,
    #[error("bead {index} has a non-finite position or a non-positive radius")]
    InvalidBead { index: usize },
    #[error("beads {first} and {second} are at the same position")]
    CoincidentBeads { first: usize, second: usize },
    #[error("temperature, viscosity, molar mass, specific volume and density must be positive")]
    InvalidConditions,
    /// The model can rotate about some axis without friction: one bead, or beads on a line.
    #[error(
        "rotational friction is singular (single bead or collinear beads); consider Options::volume_correction"
    )]
    DegenerateRotation,
    /// Numerical breakdown of the interaction matrix despite valid input.
    #[error("hydrodynamic interaction matrix is not positive definite")]
    IndefiniteMobility,
    #[error("not enough memory for the hydrodynamic interaction matrix")]
    OutOfMemory,
    #[error("model parameters must be positive and finite")]
    InvalidModel,
    /// The grid estimate of volume and radius of gyration found no stable spacing.
    #[error("volume grid did not converge")]
    VolumeNotConverged,
    /// No minibead radius gave a shell of the intended size; give the range explicitly.
    #[error("automatic minibead radius search failed; use SigmaRange::Linear")]
    SigmaSearchFailed,
    /// A minibead radius too large for any minibead to fit inside the primary model.
    #[error("minibead radius too large: empty shell")]
    EmptyShell,
}

/// Properties of a macromolecule from its structure.
pub fn compute(
    structure: &Structure,
    model: &Model,
    conditions: &Conditions,
    options: &Options,
) -> Result<Properties, Error> {
    validate_conditions(conditions)?;
    if !(model.radius.is_finite() && model.radius > 0.0) {
        return Err(Error::InvalidModel);
    }
    let policy = constants::Policy::from(options.conventions);
    let primary = match model.primary {
        Primary::Residues => primary::residue_beads(structure, model.radius, &policy),
        Primary::Atoms => primary::atomic_beads(structure, model.radius, &policy),
    };
    validate_beads(&primary)?;
    match model.representation {
        Representation::Beads => {
            bead_model(&primary, conditions, &policy, options.volume_correction)
        }
        Representation::Shell(sigma) => {
            let sigmas = sigma.resolve(&primary)?;
            extrapolation::shell_model(&primary, &sigmas, conditions, &policy)
        }
    }
}

/// Properties of a rigid bead model.
pub fn compute_beads(
    beads: &[Bead],
    conditions: &Conditions,
    options: &Options,
) -> Result<Properties, Error> {
    validate_beads(beads)?;
    validate_conditions(conditions)?;
    let policy = constants::Policy::from(options.conventions);
    bead_model(beads, conditions, &policy, options.volume_correction)
}

fn bead_model(
    beads: &[Bead],
    conditions: &Conditions,
    policy: &constants::Policy,
    volume_correction: bool,
) -> Result<Properties, Error> {
    let hydrodynamics =
        hydrodynamics::Hydrodynamics::of_beads(beads, conditions, policy, volume_correction)?;
    let geometry = geometry::Geometry::of_beads(
        beads,
        policy.volume_grid,
        policy.longest_distance_includes_single_beads,
    )?;
    Ok(radii::properties(
        &hydrodynamics,
        &geometry,
        conditions,
        policy,
    ))
}

fn validate_beads(beads: &[Bead]) -> Result<(), Error> {
    if beads.is_empty() {
        return Err(Error::EmptyModel);
    }
    let usable = |b: &Bead| {
        b.position.iter().all(|x| x.is_finite()) && b.radius.is_finite() && b.radius > 0.0
    };
    if let Some(index) = beads.iter().position(|b| !usable(b)) {
        return Err(Error::InvalidBead { index });
    }
    for (first, a) in beads.iter().enumerate() {
        if let Some(offset) = beads[first + 1..]
            .iter()
            .position(|b| b.position == a.position)
        {
            return Err(Error::CoincidentBeads {
                first,
                second: first + 1 + offset,
            });
        }
    }
    Ok(())
}

fn validate_conditions(conditions: &Conditions) -> Result<(), Error> {
    let Conditions {
        temperature,
        viscosity,
        molar_mass,
        specific_volume,
        solvent_density,
    } = *conditions;
    let positive = [
        temperature,
        viscosity,
        molar_mass,
        specific_volume,
        solvent_density,
    ];
    if positive.iter().all(|x| x.is_finite() && *x > 0.0) {
        Ok(())
    } else {
        Err(Error::InvalidConditions)
    }
}
