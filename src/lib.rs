//! Hydrodynamic properties of rigid macromolecules from bead and shell models.
//!
//! Clean-room reimplementation of the HYDROPRO 10 method (Ortega, Amorós and
//! García de la Torre, Biophys. J. 101:892, 2011). Algorithms follow the specs
//! in `docs/re/`. All quantities are SI.

mod constants;
mod diffusion;
mod friction;
mod mobility;
mod viscosity;

use nalgebra::Vector3;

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
}

#[non_exhaustive]
#[derive(Debug, thiserror::Error, PartialEq, Eq)]
pub enum Error {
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
}

/// Properties of a rigid bead model.
pub fn compute_beads(
    beads: &[Bead],
    conditions: &Conditions,
    options: &Options,
) -> Result<Properties, Error> {
    validate(beads, conditions)?;
    let policy = constants::Policy::from(options.conventions);
    let origin = if policy.centre_on_centroid {
        centroid(beads)
    } else {
        Vector3::zeros()
    };
    let centred: Vec<Bead> = beads
        .iter()
        .map(|b| Bead {
            position: (b.centre() - origin).into(),
            ..*b
        })
        .collect();
    let volume: f64 = beads
        .iter()
        .map(|b| 4.0 / 3.0 * std::f64::consts::PI * b.radius.powi(3))
        .sum();

    let gram = mobility::Gram::new(&centred, conditions.viscosity)?;
    let mut friction = friction::Friction::rigid_body(&gram);
    if options.volume_correction {
        friction.add_to_rotation(6.0 * conditions.viscosity * volume);
    }
    friction.add_rotation_floor(policy.rotation_floor);
    let diffusion =
        diffusion::Diffusion::from_friction(&friction, policy.boltzmann * conditions.temperature)?;
    let relaxation_times = diffusion.relaxation_times();
    let mut viscosity_volume = viscosity::intrinsic_viscosity_volume(&gram, conditions.viscosity)?;
    if options.volume_correction {
        viscosity_volume += 2.5 * volume;
    }
    Ok(Properties {
        translational_diffusion: diffusion.translational(),
        rotational_diffusion: diffusion.rotational(),
        centre_of_diffusion: (Vector3::from(diffusion.centre()) + origin).into(),
        relaxation_times,
        harmonic_mean_relaxation_time: diffusion::harmonic_mean(&relaxation_times),
        intrinsic_viscosity: viscosity_volume * policy.avogadro / conditions.molar_mass,
    })
}

fn validate(beads: &[Bead], conditions: &Conditions) -> Result<(), Error> {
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

fn centroid(beads: &[Bead]) -> Vector3<f64> {
    beads.iter().map(Bead::centre).sum::<Vector3<f64>>() / beads.len() as f64
}
