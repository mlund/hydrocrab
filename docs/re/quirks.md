# Quirks and what the library does

`Conventions::Hydropro2011` reproduces items marked **legacy**; `Exact` (default) fixes them.

| # | Original behaviour | Effect | Exact | Legacy |
|---|---|---|---|---|
| 1 | Cube roots as `x^0.333`, applied to CGS values | not scale invariant: for protein volumes (~10⁻²⁰ cm³) every equivalent radius is ~1.5 % too large; shell-mode V, τ, [η] inherit it through the radius round trip | `cbrt` | `powf(0.333)` on cm³ |
| 2 | 2011 constants (k=1.3805e-16, N_A=6.023e23, π=3.1416) | ~0.01–0.05 % shifts | CODATA 2018, f64 π | 2011 values |
| 3 | `Ξrr += 10⁻⁴ tr(Ξrr) I`; volume correction flags never set | negligible for proteins, but it alone keeps Ξrr invertible for collinear beads, whose axial rotation then comes out meaningless (dimer: D_r ≈ 10¹² s⁻¹); a single bead fails outright | no regulariser; degenerate Ξrr → error (see below) | regulariser |
| 4 | Shell modes: D_r, tensor, centre of diffusion at smallest σ, not extrapolated | D_t and D_r from different models | extrapolate D_r; τ_h from extrapolated τ_k; a_R(h) from τ_h | as original |
| 5 | a_R(h) = harmonic mean of radii | inconsistent with τ_h | radius of τ_h | as original |
| 6 | Covolume not reset between input cases | stale value reported | n/a (no covolume in v1; no shared state) | n/a |
| 7 | `L_max` written in Å in summary files for bead modes | unit error | n/a (no file output in v1) | n/a |
| 8 | Centre-of-diffusion lines all labelled "(x)" | cosmetic | n/a | n/a |
| 10 | Bead-mode R_g: the grid's scratch file isn't rewound between refinements, so R_g uses the first n points written over all passes (coarse ones first) | lysozyme R_g 15.42 Å instead of 16.34 Å for the accepted grid; correct only if the first grid is accepted | R_g of the accepted grid's points | stale points |
| 11 | All alternate locations (altLoc) are kept | duplicate, nearly coincident beads | first location (blank or `A`) | all |
| 12 | π = 3.1416 in unit conversions | ~2×10⁻⁶ relative | f64 π | f64 π (below printed precision; not reproduced) |
| 13 | Shell-model centre of diffusion reported in the filling's shifted frame | origin depends on the box | input frame | shifted |
| 14 | Single-precision friction and LU about a box corner | **unverified:** IgM rotation (D_r, τ) differs from ours by up to 3×10⁻³ although σ, shell sizes, D_t and [η] agree; the original reproduces its own output to ~3×10⁻⁴ across CPUs, so the gap is systematic. Single precision is the suspected cause | f64 about the centroid | f64 (not reproduced) |
| 15 | Longest distance over bead pairs only | 0 for a one-bead model | includes each bead's diameter | pairs only |
| 9 | Hydrogen test checks column 14 only | `H` in column 13 kept | element column 77–78 if present, else name | column 14 |

Oracle observation: mode-4 lysozyme under emulation reproduces all printed scalars exactly;
small Dtr couplings differ in the 3rd–4th digit (single-precision cancellation). Compare
those relative to the block scale, not elementwise.

Pinned in `tests/conventions.rs`:

- #1: a rotation radius has `a³ ∝ kTτ`, independent of k, so legacy/exact = `a_cm^−0.001`
  (1.0156 for lysozyme); observed to 5×10⁻⁴, the rest being the origin-dependent floor (#3).
- #2: `s/D_t` scales as `1/R` and `[η]` as `N_A`, so their legacy/exact ratios are exact.
- #4/#5: for a sphere `6 D_r τ_h = 1`. With automatic σ, exact gives 0.999, legacy 1.04.
  Against Stokes, exact D_r is 0.9 % off and legacy's (finest shell) 0.2 %: extrapolating
  D_r buys consistency with τ_h, not accuracy.

## Rotation of degenerate bead models

The model has no per-bead rotational friction, so Ξrr is singular for one bead and for
collinear beads. Oracle: `sphere` aborts ("Problem with LU decomposition"); `dimer_*` and
`rod5` report regulariser-dominated axial rotation. The paper's AER values were calibrated
without any rotational correction, and a 6ηV volume correction would change lysozyme τ by
tens of percent, so it can't be the silent default.

Decision: `Exact` returns an error when rotation is degenerate. `Options::volume_correction`
(opt-in, HYDRO++ style) adds the model volume's own terms, `6ηV` to rotational friction and
`2.5V` to `[η]M/N_A`, so one sphere gives exact Stokes and Einstein values. Off by default, so
protein results keep the paper's calibration.
