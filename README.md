# hydrocrab

Hydrodynamic properties of rigid macromolecules from their atomic structure: translational
and rotational diffusion, rotational relaxation times, intrinsic viscosity, sedimentation
coefficient, radius of gyration and volume.

`hydrocrab` is a Rust library implementing the method of HYDROPRO 10 (Ortega, Amorós and
García de la Torre, 2011). HYDROPRO is distributed only as executables; this is an
open-source reimplementation that reproduces its published results and runs in other
programs, including WebAssembly in a browser.

## Example

```rust
use hydrocrab::{Conditions, Model, Options, Primary, SigmaRange, Structure, compute};

let structure = Structure::from_pdb(&std::fs::read_to_string("6lyz.pdb")?)?;
let conditions = Conditions {
    temperature: 293.15,       // K
    viscosity: 1.002e-3,       // Pa·s, water at 20 °C
    molar_mass: 14.3,          // kg/mol (14 300 Da)
    specific_volume: 0.702e-3, // m³/kg (0.702 cm³/g)
    solvent_density: 998.2,    // kg/m³
};
let model = Model::shell(Primary::Residues, 4.8e-10, SigmaRange::Auto);

let p = compute(&structure, &model, &conditions, &Options::default())?;
println!("D_t = {:.3e} m²/s, τ_h = {:.2} ns", p.translational_diffusion, p.harmonic_mean_relaxation_time * 1e9);
```

For hen lysozyme this prints D_t = 1.098 × 10⁻¹⁰ m²/s and τ_h = 8.00 ns. The full program is
`examples/lysozyme.rs`:

```sh
cargo run --release --example lysozyme -- tests/fixtures/6lyz.pdb
```

To use the library, add it to `Cargo.toml` (it is not yet on crates.io):

```toml
[dependencies]
hydrocrab = { git = "https://github.com/mlund/hydrocrab" }
```

## How it works

Each atom or residue becomes a sphere, the *primary model*. Hydrodynamic interactions
between spheres follow the Rotne–Prager–Yamakawa tensor; solving for the forces under rigid
motion and straining flow gives the friction, diffusion and viscosity of the whole particle.

A model can enter the calculation in two ways:

| HYDROPRO type | `Model` | Primary spheres | Recommended radius |
|---|---|---|---|
| 1 | `Model::shell(Primary::Atoms, r, σ)` | non-hydrogen atoms | 2.9 Å |
| 2 | `Model::shell(Primary::Residues, r, σ)` | Cα (and P of nucleotides) | 4.8 Å |
| 4 | `Model::beads(Primary::Residues, r)` | Cα (and P of nucleotides) | 6.1 Å |

- **Beads** use the overlapping primary spheres directly. Fast: lysozyme takes about 1 ms.
- **Shells** cover the surface of the primary spheres with small spheres of radius σ,
  compute each property for several σ, and extrapolate to σ → 0. The recommended radii
  above were fitted by Ortega et al. to experimental data for these settings.

`compute_beads` accepts any rigid bead model directly, for coarse-grained models built
elsewhere.

All quantities are SI: lengths in m, diffusion in m²/s, times in s, viscosity in Pa·s, molar
mass in kg/mol, intrinsic viscosity in m³/kg and sedimentation coefficients in s
(1 Svedberg = 10⁻¹³ s).

## Agreement with HYDROPRO

`Options::conventions` selects between two numerical conventions:

- **`Exact`** (default) uses CODATA 2018 constants and exact arithmetic.
- **`Hydropro2011`** reproduces the original program, including its approximations.

With `Hydropro2011`, the tests reproduce every property that HYDROPRO prints, to its four
significant figures, for lysozyme (types 1, 2 and 4), urease (type 4) and small test
models. The exception is the rotation of the IgM pentamer (type 2), which agrees to 0.3 %
although its shells are identical; we suspect the original's single-precision arithmetic.

The two conventions differ where the original departs from its own method. For proteins
the main differences are:

- **Equivalent radii** are about 1.5 % larger in HYDROPRO, which takes cube roots as
  x^0.333 of values in cm³.
- **Shell models:** HYDROPRO extrapolates the relaxation times but takes the rotational
  diffusion coefficient at the finest shell; for a sphere the two disagree by 4 %. `Exact`
  extrapolates both, so they agree.
- **Radius of gyration (type 4):** HYDROPRO reuses grid points from an abandoned coarser
  grid; for lysozyme it reports 15.4 Å where its own grid gives 16.3 Å.

`docs/re/quirks.md` lists all fifteen differences, and `docs/re/` specifies the algorithms.

`Options::volume_correction` adds the friction of the model's own volume, as in HYDRO++.
It is off by default because HYDROPRO's recommended radii were fitted without it. With
it, a single sphere obeys the Stokes and Einstein laws exactly; without it, a single sphere
or a straight chain of spheres has no rotational friction about its axis, and the
calculation stops with an error.

## Performance

On an Apple M4 (10 cores, multithreaded, f64):

| Calculation | Time |
|---|---|
| lysozyme, type 4 (129 beads) | 1.3 ms |
| lysozyme, type 2 (six shells, up to 1814 beads) | 0.44 s |
| lysozyme, type 1 (six shells) | 0.43 s |
| urease, type 4 (4998 beads) | 5.8 s, 1.8 GB |

The cost and memory are set by one dense linear solve with three unknowns per bead; memory
grows as N² and time as N³. Run `cargo bench` to reproduce.

## WebAssembly

The library has no file, clock or thread dependencies in its core. Build without the
default `parallel` feature:

```sh
cargo build --release --target wasm32-unknown-unknown --no-default-features
```

WebAssembly is limited to 4 GB of memory, so bead models up to about 7000 beads fit.

## Not included

HYDROPRO also computes small-angle scattering profiles, distance distributions and the
covolume, and reads its own input file format; this library does not. A PDB file with
several `MODEL`s is read as one structure, which suits biological assemblies; pass a single
model of an NMR ensemble.

## Citation

If you use this library, cite the method:

> A. Ortega, D. Amorós, J. García de la Torre. Prediction of hydrodynamic and other
> solution properties of rigid proteins from atomic- and residue-level models.
> *Biophys. J.* 101:892–898 (2011). doi:10.1016/j.bpj.2011.06.046

## Provenance

The algorithms were recovered from the HYDROPRO 10 Linux executable by static analysis and
checked against its output (`docs/re/`). The library contains no code from HYDROPRO. The
test fixtures include HYDROPRO's published example output and runs of the original program
on small models (`tests/fixtures/`).

## License

MIT OR Apache-2.0, at your option.
