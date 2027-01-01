"""Makes the interfaces of Fig. C1 from those of Fig. 3, and says how far the stored ones are from them.

Usage: python rescale_interfaces.py [OUT.csv]

Both figures show the same run at Oh 0.030. Input: interfaces-oh0.030.csv and frames.csv of fig03-collapse/data. (a,d): r, z. (b,c): r, z - z_n over |tau|^p; (e,f): r, z - z_b over |tau|^p;
p = 2/3 in (b,e) and 0.607 in (c,f). The interfaces stored for Fig. C1 were read back from a drawing, cut at its frame and rounded. Printed: the largest distance from one of their points to an end of a
segment made here, in bubble radii.
"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
POWER = {"a": 0, "b": 2 / 3, "c": .607, "d": 0, "e": 2 / 3, "f": .607}


def rows(path):
    with open(ROOT / path, newline="") as handle:
        return list(csv.DictReader(line for line in handle if line[0] != "#"))


surfaces, stored, origin, worst = {}, {}, {}, 0.
for r in rows("fig03-collapse/data/interfaces-oh0.030.csv"):
    surfaces.setdefault(float(r["tau"]), []).append([float(r[k]) for k in ("r1", "z1", "r2", "z2")])
for r in rows("fig03-collapse/data/frames.csv"):
    if float(r["Oh"]) == .030:
        origin[float(r["tau"])] = float(r["z0"])
for r in rows("figC1-two-rescalings/data/interfaces.csv"):
    stored.setdefault((r["panel"], float(r["tau_abs"])), []).append([float(r[k]) for k in ("x1", "y1", "x2", "y2")])
lines = ["panel,tau_abs,x1,y1,x2,y2"]
for (panel, tau_abs), points in stored.items():
    tau = min((t for t in surfaces if (t < 0) == (panel in "abc")), key=lambda t: abs(abs(t) - tau_abs))
    at = min(origin, key=lambda t: abs(t - tau))
    unit = abs(tau) ** POWER[panel]
    ends = (np.array(surfaces[tau]).reshape(-1, 2) - [0, origin[at] if POWER[panel] else 0]) / unit
    ends = np.vstack([ends, ends * [-1, 1]])                            # both sides of the axis
    lines += [f"{panel},{abs(tau):.3e}," + ",".join(f"{x:.5g}" for x in s) for s in ends.reshape(-1, 4)]
    worst = max(worst, cKDTree(ends).query(np.array(points).reshape(-1, 2))[0].max() * unit)
if sys.argv[1:]:
    Path(sys.argv[1]).write_text("\n".join(lines) + "\n")
print(f"{len(stored)} interfaces, {sum(map(len, stored.values()))} stored segments; largest distance {worst:.1e}")
