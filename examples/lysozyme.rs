// SPDX-License-Identifier: MIT OR Apache-2.0

//! Hydrodynamic properties of a protein from a PDB file.
//!
//! cargo run --release --example lysozyme -- tests/fixtures/6lyz.pdb

use hydrocrab::{Conditions, Model, Options, Primary, SigmaRange, Structure, compute};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args()
        .nth(1)
        .ok_or("usage: lysozyme <file.pdb>")?;
    let structure = Structure::from_pdb(&std::fs::read_to_string(path)?)?;

    // Water at 20 °C; lysozyme's molar mass and partial specific volume. SI units throughout.
    let conditions = Conditions {
        temperature: 293.15,       // K
        viscosity: 1.002e-3,       // Pa·s
        molar_mass: 14.3,          // kg/mol (14 300 Da)
        specific_volume: 0.702e-3, // m³/kg (0.702 cm³/g)
        solvent_density: 998.2,    // kg/m³
    };
    // HYDROPRO's residue-level shell model: Cα beads of 4.8 Å, automatic minibead sizes.
    let model = Model::shell(Primary::Residues, 4.8e-10, SigmaRange::Auto);

    let p = compute(&structure, &model, &conditions, &Options::default())?;

    println!(
        "translational diffusion  {:.3e} m²/s",
        p.translational_diffusion
    );
    println!(
        "rotational diffusion     {:.3e} 1/s",
        p.rotational_diffusion
    );
    println!(
        "correlation time τ_h     {:.2} ns",
        p.harmonic_mean_relaxation_time * 1e9
    );
    println!(
        "sedimentation            {:.2} S",
        p.sedimentation_coefficient / 1e-13
    );
    println!(
        "intrinsic viscosity      {:.2} cm³/g",
        p.intrinsic_viscosity * 1e3
    );
    println!(
        "radius of gyration       {:.1} Å",
        p.radius_of_gyration * 1e10
    );
    Ok(())
}
