"""Basilisk rows of one Oh from closure to r_j = 1, put together by the simulation side from an inner run and its outer jet. Usage: build_outer.py TABLE OH

TABLE: r_j, We_j, Q_j, tau, cells_per_rj, level, run; one line per row to be drawn, Q_j without pi. Stops if Q_j^2 = We_j r_j^3 fails by more than 0.5% (Q_j has few digits at small r_j).
Runs named L<level>-<run> carry the inner run on at a lower level: base from the solver's own fit at every step, the row a straight-line fit through the steps within 2% in r_j.
All other rows: base rebuilt from a saved surface. Writes data/basilisk-outer-<Oh>.csv for m4a_data.py and data/curves/basilisk_outer_<Oh>.csv for m4.py; no value is changed.
"""
import csv
import sys

import numpy as np

from common import DATA

table, oh = sys.argv[1], float(sys.argv[2])
with open(table, newline="") as handle:
    rows = sorted(csv.DictReader(handle), key=lambda x: float(x["r_j"]))
r, we, q = np.array([[float(x[k]) for k in ("r_j", "We_j", "Q_j")] for x in rows]).T
assert abs(q / np.sqrt(we * r ** 3) - 1).max() < 5e-3, "Q_j does not follow from We_j without pi"
name = f"{1000 * oh:03.0f}"
with open(DATA / f"basilisk-outer-{name}.csv", "w") as out:
    out.write("Oh,run,source,r_j,We_j,cells_across_rj,level\n")
    out.writelines(f"{oh:g},{x['run']},{'log-fit' if x['run'][0] == 'L' else 'surface'},{x['r_j']},{x['We_j']},{x['cells_per_rj']},{x['level']}\n" for x in rows)
with open(DATA / "curves" / f"basilisk_outer_{name}.csv", "w") as out:
    out.write(f"# Oh={oh:g}; solver=Basilisk two-phase, runs {', '.join(dict.fromkeys(x['run'] for x in rows))}; valid r_j={r[0]:g} to {r[-1]:g}\n# rows as drawn, put together by the simulation side; Q_j without pi\n# valid: at least 20 cells per r_j\nr_j,We_j,Q_j,Re_j,valid\n")
    out.writelines(f"{a:g},{w:g},{np.sqrt(w * a ** 3):.6g},{np.sqrt(w * a) / oh:.5g},{int(float(x['cells_per_rj']) >= 20)}\n" for a, w, x in zip(r, we, rows))
i = np.flatnonzero((we[:-1] > 1) & (we[1:] <= 1))
print(f"Oh {oh:g}: {len(rows)} rows, r_j {r[0]:g} to {r[-1]:g}; We_j = 1 at", *(f"{np.exp(np.interp(0, -np.log(we[k:k + 2]), np.log(r[k:k + 2]))):.4f}" for k in i))
