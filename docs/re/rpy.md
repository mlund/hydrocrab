# Hydrodynamic interaction supermatrix

Routine: `build_supermatrix_3n_square_`. Only the 3N (translational) supermatrix is used;
6N builders are present but unreachable (observed).

Everything is scaled by 6πη, so η never appears: `B = 6πη · T`.

For beads i, j with radii `a_i`, `a_j`, `r = |r_j − r_i|`, `r̂ = (r_j − r_i)/r`:

- **Self:** `B_ii = I / a_i`.
- **Overlapping** if `(a_i + a_j)/r > 1.01` (float32 1.0099999905):
  `ā = ∛((a_i³ + a_j³)/2)`,
  `B_ij = (1/ā)[(1 − 9r/(32ā)) I + (3r/(32ā)) r̂r̂ᵀ]`.
  This is the equal-radius RPY overlap form evaluated at a mean radius; no separate case for
  unequal radii or full containment (observed).
- **Otherwise (RPY, unequal radii):** `s = (a_i² + a_j²)/r²`,
  `B_ij = (0.75/r)[(1 + s/3) I + (1 − s) r̂r̂ᵀ]`.
- `B_ji = B_ijᵀ` (symmetric).

The 1.01 threshold makes near-touching beads (gap < 1 %) use the overlap form; the two forms
are continuous only at equal radii and `r = 2a`.

Solve: friction blocks `C = B⁻¹` (original: single-precision LU + explicit inverse). B is
symmetric positive definite for RPY, so a Cholesky solve gives the same C.
