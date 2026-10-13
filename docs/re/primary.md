# Modes and primary model

Routines: `read_hydropro_`, `pdb_mp_read_pdb_coords_`, `atoms_to_primary_`.

## Modes (observed)

| Mode | Primary model | Hydrodynamic model |
|---|---|---|
| 1 | atomic | shell, extrapolated to σ → 0 |
| 2 | residue | shell, extrapolated to σ → 0 |
| 3 | atomic | primary beads used directly |
| 4 | residue | primary beads used directly |

Mode 3 runs but is undocumented and unrecommended; the library omits it.

## PDB record selection (observed)

Fixed columns, 1-based.

- **Atomic** (modes 1, 3): keep `ATOM`, and `HETATM` unless residue name (18–20) is `HOH`.
  Drop the record if column 14 is `H`.
  - Column 13 is not checked, so hydrogens named with `H` in column 13 (e.g. `HG11`) are kept
    (inferred from the test; see quirks).
- **Residue** (modes 2, 4): keep `ATOM` only, where columns 14–15 are `CA`, or column 14 is
  `P` (one element per nucleotide).
- Coordinates from columns 31–38, 39–46, 47–54.
- No altLoc, MODEL/ENDMDL, or chain handling: every matching record is used.

## Primary model (observed)

One sphere per selected record, centred on the atom, all with radius `a = AER` (user input,
Å). No per-residue radii, no scaling. The `1.4/AER` scaling seen in `*-pri.bea` is a
visualisation-only output.
