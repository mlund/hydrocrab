# Friction, diffusion tensor, centre of diffusion, relaxation

Routines: `friction_diffusion_origin_square_`, `ftr_to_f66_`, `d66_to_dtr_`,
`diffusion_center_of_diffusion_`, `drr_eigen_relax_`, `rotrlx_`, `anisdelta_`.
Reduced units: friction / 6πη, diffusion · 6πη / kT.

## Friction about the coordinate origin (observed)

With `C_ij` the 3×3 blocks of `B⁻¹` and bead positions `r_i` as stored (shifted frame in shell
modes, raw PDB frame in bead modes):

- `Ξtt = Σ_ij C_ij`
- `Ξtr = −Σ_ij C_ij U(r_j)`
- `Ξrr = −Σ_ij U(r_i) C_ij U(r_j)`
- Then `Ξrr += 10⁻⁴ · tr(Ξrr) · I` **always** (regulariser; the intended volume correction
  `6ηV` is behind a flag that is never set; see quirks).

`F = [[Ξtt, Ξtr], [Ξtrᵀ, Ξrr]]` (6×6), `D = F⁻¹` (Gauss–Jordan, no pivoting).

## Centre of diffusion (observed)

From blocks `Drr`, `Drt` of D at the origin:

- `w = (Drt₂₃ − Drt₃₂, Drt₃₁ − Drt₁₃, Drt₁₂ − Drt₂₁)`
- `r_C = (tr(Drr) I − Drr)⁻¹ w`
- With `U = U(r_C)`:
  `Dtt(C) = Dtt − U Drr U + Dtr U − U Drt`,
  `Drt(C) = Drt + Drr U`, `Dtr(C) = Drt(C)ᵀ`, `Drr` unchanged.
- `D_t = tr Dtt(C) / 3`, `D_r = tr Drr / 3`.

Printed 6×6 matrix and centre are the values at C (inferred from output).

## Relaxation times (observed)

Eigenvalues `λ₁ ≤ λ₂ ≤ λ₃` of `Drr` (closed-form cubic). `D = D_r`,
`Δ = √(λ₁² + λ₂² + λ₃² − λ₁λ₂ − λ₁λ₃ − λ₂λ₃)`.

- `1/τ₁ = 6D − 2Δ`
- `1/τ_{k+1} = 3(D + λ_k)`, k = 1..3
- `1/τ₅ = 6D + 2Δ`
- `τ_h = 5 / Σ_k (1/τ_k)` (harmonic mean)
