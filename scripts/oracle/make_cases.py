"""Write synthetic oracle cases: small bead models whose hydrodynamics are easy to reason about.

Usage: python3 make_cases.py OUTDIR
Each case gets OUTDIR/<name>/{model.pdb, hydropro.dat}; run them with run.sh.
"""

import sys
from pathlib import Path

# Shared solution conditions; values are arbitrary but fixed so fixtures stay comparable.
CONDITIONS = """20.,               !T (C)
0.01,              !ETA (poise)
10000.,            !M (Da)
0.73,              !vbar (cm3/g)
1.0,               !solvent density (g/cm3)
0                  !NQ
0                  !NINT
0,                 !MC trials
1                  !IDIF
*
"""

# (name, mode, AER, sigma range or None, bead centres in Å)
CASES = [
    ("sphere", 4, 5.0, None, [(0, 0, 0)]),
    ("dimer_touching", 4, 5.0, None, [(0, 0, 0), (10, 0, 0)]),
    ("dimer_overlapping", 4, 5.0, None, [(0, 0, 0), (6, 0, 0)]),
    # Non-planar, unequal arms: centre of diffusion is off the centroid.
    ("trimer_skew", 4, 5.0, None, [(0, 0, 0), (12, 0, 0), (12, 15, 7)]),
    ("rod5", 4, 5.0, None, [(10.0 * i, 0, 0) for i in range(5)]),
    # Shell cases with explicit σ so filling/shell counts are reproducible.
    ("sphere_shell", 2, 10.0, (3, 1.0, 2.0), [(0, 0, 0)]),
    ("dimer_shell", 2, 10.0, (3, 1.5, 2.5), [(0, 0, 0), (15, 0, 0)]),
]


def pdb(centres):
    lines = []
    for n, (x, y, z) in enumerate(centres, start=1):
        lines.append(
            f"ATOM  {n:5d}  CA  ALA A{n:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C"
        )
    return "\n".join(lines + ["END", ""])


def dat(name, mode, aer, sigma):
    head = f"{name}\n{name}\nmodel.pdb\n{mode}\n{aer},\n"
    if mode in (1, 2):
        n, lo, hi = sigma
        head += f"{n},\n{lo},\n{hi},\n"
    return head + CONDITIONS


def main(out):
    for name, mode, aer, sigma, centres in CASES:
        case = Path(out) / name
        case.mkdir(parents=True, exist_ok=True)
        (case / "model.pdb").write_text(pdb(centres))
        (case / "hydropro.dat").write_text(dat(name, mode, aer, sigma))
        print(case)


if __name__ == "__main__":
    main(sys.argv[1])
