# Filling and shell models (modes 1, 2)

Routines: `primary_to_filling_`, `filling_to_shell_`, `estimate_sigmas_`, `test_distance_`.

## Frame (observed)

Shift every primary centre by `s_d = min_i(c_id) − a` per axis, so the model starts at the
origin. Box extent `X_d = max_i(c_id) + a` after the shift. Filling and shell beads stay in
this shifted frame; the printed centre of diffusion is in it too (inferred from output).

## Filling: hexagonal close-packed lattice of spheres of radius σ (observed)

Lattice indices `i = 1..nx`, `j = 1..ny`, `k = 1..nz`:

- `nx = ⌊(X_x + 2σ) / 2σ⌋`, `ny = ⌊X_y / (√3 σ)⌋ + 1`, `nz = ⌊X_z / (√(8/3) σ)⌋ + 1`
- `x = 2σ(i−1) + σ·[j odd] + σ·[k even]`
- `y = σ + √3 σ (j−1) + (σ/√3)·[k even]`
- `z = σ + √(8/3) σ (k−1)`

A lattice point is a filling bead if it lies inside any primary sphere: `|p − c| ≤ a`.
The minibead's own radius is not subtracted. Constants: √3 = 1.7320508, √(8/3) = 1.6329932,
1/√3 = 0.57735026 (float32).

Loop order is k, j, i; output order follows it. Order matters only for reproducing
floating-point summation, not results.

## Shell (observed)

A filling bead is a shell bead if fewer than 12 other filling beads lie within `2.1σ`
(fully surrounded beads in HCP have exactly 12 neighbours at 2σ). Shell beads keep radius σ.
No cap on the number of shell beads `Ns`.

## Automatic σ range, `NSIG = −1` (observed)

1. `L = 2 R_g`, with `R_g` the point-mass radius of gyration of primary centres
   (`R_g² = Σ_ij |c_i − c_j|² / 2N²`).
2. σ_max: start `σ = L/20`, `f = 2`. Build filling + shell, count `Ns`.
   Stop when `200 ≤ Ns ≤ 400`; else `f ← f^0.66` and `σ ← σ·f` if `Ns > 400`, `σ ← σ/f` if
   `Ns < 200`.
3. σ_min: same from `σ = L/√2000`, target `1800 ≤ Ns ≤ 2000`.
4. Give up (program stops) if a target isn't met within 9 builds.
5. `n = 6`; `σ_m = σ_max − (m−1)(σ_max − σ_min)/5`, `m = 1..6` (largest first).

Explicit `NSIG = n > 1` with `σ_min`, `σ_max`: same equal spacing, `n ≤ 99`.

## To confirm with oracle

- Neighbour count uses `≤ 2.1σ` per axis box then squared distance: confirm `<` vs `≤` at the
  boundary is irrelevant (HCP neighbours sit at 2σ, next shell at 2√2σ).
- Behaviour when the iteration in step 2 or 3 fails (message text).
