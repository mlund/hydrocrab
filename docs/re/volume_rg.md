# Volume, radius of gyration, longest distance

Routines: `rg_vol_from_filling_`, `filling_square_`, `gyrten_pointlike_`,
`geometric_properties_`, `longest_distance_`.

## Shell modes 1, 2 (observed)

Per σ, from the filling model (not the shell):

- `V(σ) = N_fill · (4/3)π σ³ / 0.739`. That is, bead volume over packing fraction ≈ lattice
  cell volume. 0.739 approximates π/√18 = 0.7405 (inferred); exact bytes to confirm.
  Constants 4/3 and π are float32 1.3333 and 3.1416 (low precision; see quirks).
- `R_g(σ)` = point-mass radius of gyration of filling centres: `R_g² = tr T`,
  `T = (1/N) Σ (r − r̄)(r − r̄)ᵀ`. No bead self-term.

Both go through the σ → 0 extrapolation (see extrapolation.md).

## Bead modes 3, 4 (observed)

Cubic-grid estimate over the primary spheres:

1. `V₀ = (4/3)π Σ a³` (overlap ignored).
2. Grid spacing `h = 0.1 (3V₀ / 4π)^0.333`.
3. Count grid points strictly inside any primary sphere (`|p − c| < a`), over the primary
   bounding box.
4. Accept if `3200 ≤ N_in ≤ 4800`; else `h ← h (N_in / 4000)^0.333` and repeat.
5. `V = N_in · h³` (box volume / grid cells; to confirm), `R_g` = point-mass R_g of inside points.

To confirm: grid counts per axis and the exact cell-volume expression.

## Longest distance (observed)

All modes, on the primary model: `L_max = max_{i<j} (|c_i − c_j| + a_i + a_j)`; 0 for one
element. Not extrapolated.
