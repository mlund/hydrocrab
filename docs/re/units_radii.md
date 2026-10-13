# Physical units, sedimentation, equivalent radii

Routines: `reduced_to_physical_`, `calculate_equiv_radii_`, `write_properties_`.
CGS throughout. Length unit `L = 10⁻⁸ cm` (1 Å).

## Constants (observed, float32)

| | value |
|---|---|
| k_B | 1.3805e-16 erg/K |
| N_A | 6.023e23 mol⁻¹ |
| R | 8.314751e7 erg/(mol K) |
| π | 3.1416 (and 6π = 18.8496, 8π = 25.1328) |
| cube root | `x^0.333` everywhere |

T in kelvin = t(°C) + 273.15 (confirmed: two-bead oracle D_t matches a hand calculation).

## Reduced → physical (observed)

- `u_tt = kT/(6πηL)`, `u_tr = u_tt/L`, `u_rr = u_tt/L²`, `u_time = 1/u_rr`
- `Dtt·u_tt`, `Dtr·u_tr`, `Drr·u_rr`, `τ·u_time`, `R_g·L`, `L_max·L`, `r_C·L`, `V·L³`
- `[η] = [η]_red · L³ N_A / M`
- `s = M (1 − v̄ρ) D_t / (R T)`, printed in Svedberg (×10¹³)

## Equivalent radii (observed)

Each −1 if its input ≤ 0.

| radius | formula |
|---|---|
| a_D (translation) | kT / (6πη D_t) |
| a_G (gyration) | √(5/3) R_g |
| a_V (volume) | (3V/4π)^0.333 |
| a_Rk (rotation k) | (6kT τ_k / 8πη)^0.333 |
| a_R(h) | 5 / Σ_k (1/a_Rk) — harmonic mean of radii, not radius of τ_h |
| a_[η] | (3[η]M / 10πN_A)^0.333 |
| a_Lmax | L_max / 2 |

Verified on lysozyme mode 4 to 4 significant figures (all rows).
