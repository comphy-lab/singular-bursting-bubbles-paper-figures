"""Basilisk rows of the run with the finest cells near the axis at one Oh for m4a_data.py. Usage: build_fine.py OH JET_TABLE [FINER_JET_TABLE]

JET_TABLE: run, level, r_j, We_j, cells_per_rj, one row per saved surface. Writes data/basilisk-fine-<Oh>.csv: the rows of the first table with at least 20 cells across r_j, no value changed.
A second table, of a finer run, is only compared: prints its We_j over that of the first at the radii that both have.
"""
import csv
import sys

import numpy as np

from common import DATA

oh, tables = float(sys.argv[1]), []
for path in sys.argv[2:]:
    with open(path, newline="") as handle:
        rows = [x for x in csv.DictReader(handle) if float(x["cells_per_rj"]) >= 20]
    tables.append(sorted(rows, key=lambda x: float(x["r_j"])))
with open(DATA / f"basilisk-fine-{1000 * oh:03.0f}.csv", "w") as out:
    out.write("Oh,run,source,r_j,We_j,cells_across_rj,level\n")
    out.writelines(f"{oh:g},{x['run']},surface,{x['r_j']},{x['We_j']},{x['cells_per_rj']},{x['level']}\n" for x in tables[0])
curves = [np.array([[float(x["r_j"]), float(x["We_j"])] for x in rows]) for rows in tables]
for (b, two), (a, one) in zip(zip(curves[:1], tables), zip(curves[1:], tables[1:])):
    r = b[(b[:, 0] >= a[0, 0]) & (b[:, 0] <= a[-1, 0]), 0]
    off = 100 * (np.exp(np.interp(np.log(r), *np.log(a).T) - np.interp(np.log(r), *np.log(b).T)) - 1)
    print(f"{one[0]['run']} over {two[0]['run']}: {off.min():+.2f} to {off.max():+.2f}% at {len(r)} radii, {r[0]:g} to {r[-1]:g}; from r_j 0.003 on {off[r >= .003].min():+.2f} to {off[r >= .003].max():+.2f}%")
