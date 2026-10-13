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

## Bead modes 3, 4 (observed; reproduces oracle dimers to 4 figures)

Cubic grid over the primary spheres (`filling_square_`, target `N = 4000`):

1. `V₀ = (4/3)π Σ a³` (overlap ignored; π = 3.1416).
2. Box per axis: `[min(c − a), max(c + a)]`. Spacing `h = 0.1 (3V₀/4π)^0.333`.
3. Points at box corners: `x = x_min + i h`, `i = 0 … n_x − 1`, `n_x = ⌊(x_max − x_min)/h + 1⌋`.
4. A point is inside if `|p − c|² < a²` (strict) for some bead.
5. Accept if `0.8N ≤ n_in ≤ 1.2N`; else `h ← h (n_in/N)^0.333333` and rebuild. No iteration cap.
6. `V = n_in V_box / (n_x n_y n_z)`. Inside points are written (x outermost, z innermost) to
   a scratch file that is never rewound between refinements; `R_g` is the point-mass R_g of
   the first `n_in` points read back, so earlier, coarser passes leak in (quirk #10).

The corner grid covers less than the box when `(x_max − x_min)/h` isn't whole, and
`V_box/(n_x n_y n_z)` isn't the cell volume, so V is biased (about −2 to −4 % for dimers).
`Exact` uses cell centres and `V = n_in h³` instead.

## Longest distance (observed)

All modes, on the primary model: `L_max = max_{i<j} (|c_i − c_j| + a_i + a_j)`; 0 for one
element. Not extrapolated.
