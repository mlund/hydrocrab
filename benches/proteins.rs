// SPDX-License-Identifier: MIT OR Apache-2.0

//! HYDROPRO's example calculations, timed. Data for any later f32/GPU decision.

#![allow(clippy::unwrap_used)] // benchmark setup: failure should stop the run

use criterion::{Criterion, criterion_group, criterion_main};
use hydrocrab::{Conditions, Model, Options, Primary, SigmaRange, Structure, compute};
use std::hint::black_box;
use std::time::Duration;

fn structure(name: &str) -> Structure {
    let path = format!("{}/tests/fixtures/{name}", env!("CARGO_MANIFEST_DIR"));
    Structure::from_pdb(&std::fs::read_to_string(path).unwrap()).unwrap()
}

/// 20 °C water; molar mass in Da, specific volume in cm³/g.
const fn conditions(dalton: f64, specific_volume: f64) -> Conditions {
    Conditions {
        temperature: 293.15,
        viscosity: 1.0e-3,
        molar_mass: dalton * 1e-3,
        specific_volume: specific_volume * 1e-3,
        solvent_density: 1000.0,
    }
}

fn lysozyme(c: &mut Criterion) {
    let lysozyme = structure("6lyz.pdb");
    let solution = conditions(14_320.0, 0.702);
    let cases = [
        (
            "residue beads (type 4)",
            Model::beads(Primary::Residues, 6.1e-10),
        ),
        (
            "residue shell, auto σ (type 2)",
            Model::shell(Primary::Residues, 4.8e-10, SigmaRange::Auto),
        ),
        (
            "atomic shell, 6 σ (type 1)",
            Model::shell(
                Primary::Atoms,
                2.9e-10,
                SigmaRange::Linear {
                    count: 6,
                    min: 1.0e-10,
                    max: 2.0e-10,
                },
            ),
        ),
    ];
    let mut group = c.benchmark_group("lysozyme");
    group.sample_size(10);
    for (name, model) in cases {
        group.bench_function(name, |b| {
            b.iter(|| compute(black_box(&lysozyme), &model, &solution, &Options::default()))
        });
    }
    group.finish();
}

/// 4998 residue beads: a 15 000-unknown dense solve, the largest example.
fn urease(c: &mut Criterion) {
    let urease = structure("3la4.pdb");
    let solution = conditions(480_000.0, 0.73);
    let model = Model::beads(Primary::Residues, 6.1e-10);
    let mut group = c.benchmark_group("urease");
    group
        .sample_size(10)
        .measurement_time(Duration::from_secs(60));
    group.bench_function("residue beads (type 4)", |b| {
        b.iter(|| compute(black_box(&urease), &model, &solution, &Options::default()));
    });
    group.finish();
}

criterion_group!(benches, lysozyme, urease);
criterion_main!(benches);
