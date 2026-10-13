# Clean-room specs

What HYDROPRO 10 (Linux build, Sept 2011, sha256 `828057f9…`) computes, recovered by static
analysis (rea 6.4 + Ghidra 12.1.4) and checked against its output. Specs state behaviour as
prose and equations only; no decompiled code. The Rust is written from these files.

Each claim cites the routine (symbol name in the binary) and is marked **observed** (seen in
code or constants) or **inferred**. Decompiler evidence is kept outside the repo.

| Spec | Covers |
|---|---|
| [primary.md](primary.md) | modes, PDB selection, primary model |
| [shell.md](shell.md) | filling lattice, shell, automatic σ range |
| [volume_rg.md](volume_rg.md) | volume, radius of gyration, longest distance |
| [rpy.md](rpy.md) | hydrodynamic interaction supermatrix |
| [friction_diffusion.md](friction_diffusion.md) | friction, diffusion tensor, centre of diffusion, relaxation |
| [viscosity.md](viscosity.md) | intrinsic viscosity |
| [extrapolation.md](extrapolation.md) | σ → 0 extrapolation in shell modes |
| [units_radii.md](units_radii.md) | physical units, sedimentation, equivalent radii |
| [quirks.md](quirks.md) | deviations from intent; what the library fixes |

Notation: `I` identity, `r̂r̂ᵀ` outer product of a unit vector, `U(v)` the cross-product
matrix (`U(v)w = v × w`), `tr` trace. Lengths in Å unless stated.
