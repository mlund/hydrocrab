# σ → 0 extrapolation (modes 1, 2)

Routines: `extrapolate_shell_radii_`, `ajuste_`, `properties_from_equiv_radii_`.

## Flow (observed)

For each σ (largest first): build filling and shell, compute V, R_g on the filling and the
full hydrodynamics on the shell, convert to physical units and to **equivalent radii**
(units_radii.md). Store nine radii per σ:

`a_G, a_V, a_D (translation), a_[η], a_R1 … a_R5`.

## Fit (observed)

Each radius independently: unweighted linear least squares `a(σ) = a₀ + a₁σ` over all σ;
keep the intercept `a₀`. (General polynomial normal equations with degree 1; residual and
correlation are computed but only for diagnostics.)

Properties back from `a₀`: `D_t = kT/(6πη a_D)`, `R_g = a_G/√(5/3)`, `V = a_V³ · 3/(4π)`…
inverse of the forward formulas, with the same 0.333 exponent (see units_radii.md, quirks.md).

## Not extrapolated (observed)

- `D_r`, the 6×6 tensor and centre of diffusion: values of the **last** (smallest) σ.
- `a_R(h)`: harmonic mean of `a_R1..5` of the last σ.
- `L_max`, covolume.

Consequence: in shell modes, printed `D_t ≠ tr(Dtt)/3` and `τ_h ≠ 1/(6D_r)`.
