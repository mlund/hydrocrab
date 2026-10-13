# Intrinsic viscosity

Routines: `intrinsic_viscosity_no_correction_`, `viscosity_correction_` (never active).
Uses the same friction blocks `C_ij = (B⁻¹)_ij` as friction_diffusion.md.

## Viscosity centre (observed)

Solve `A x_v = t` (3×3), with `S = Σ_ij C_ij`, `s_ij = r_i + r_j`, and component indices
k, l:

- `A_kk = 8 S_kk + 6 Σ_{l≠k} S_ll`, `A_kl = S_kl + S_lk` (k ≠ l)
- `t_k = Σ_ij [ 4 C_kk s_k + Σ_{l≠k} ( (3C_kl − 2C_lk) r_il + (3C_lk − 2C_kl) r_jl + 3 C_ll s_k ) ]`,
  with `C = C_ij`, `s = s_ij`.

## Sums and result (observed)

Shift positions by `−x_v`. Over all pairs i, j and components k, l ≠ k:

- `S1 = Σ C_kk r_ik r_jk`
- `S2 = Σ C_lk r_ik r_jl`
- `S3 = Σ C_kl r_ik r_jl`
- `S4 = Σ C_ll r_ik r_jk`

`[η]_red = 6π (S1/15 + S2/20 + S4/20 − S3/30)` (6π as float32 18.8495407).
Physical: `[η] = [η]_red · N_A L³ / M` (see units_radii.md).

No volume correction is applied in any mode (`2.5 V` term exists but its flag is never set).

To confirm: the indexing convention of C_kl vs C_lk against a hand-built 2-bead case.
