# Test fixtures

- `*-res.txt`, `hydropro.dat`: output and input of HYDROPRO 10 (Linux build, September 2011),
  shipped with its distribution. Used as reference values only.
- `6lyz.pdb` (lysozyme), `2rcj.pdb` (IgM), `3la4.pdb` (urease): Protein Data Bank entries.

| Fixture | Mode | Primary model | AER (Å) |
|---|---|---|---|
| lysozyme29-1 | 1 | atomic, shell | 2.9 |
| lysozyme48-2 | 2 | residue, shell | 4.8 |
| lysozyme61-4 | 4 | residue, beads | 6.1 |
| IgM48-2 | 2 | residue, shell | 4.8 |
| Urease61-4 | 4 | residue, beads | 6.1 |

## `oracle/`

Synthetic bead models run through the same binary (`scripts/oracle/`): `make_cases.py`
writes the inputs, `run.sh` runs them under Docker. Each directory holds `model.pdb`,
`hydropro.dat` and the binary's `*-res.txt`. A single sphere is absent because the original
aborts on it (singular rotational friction; see `docs/re/quirks.md`).
