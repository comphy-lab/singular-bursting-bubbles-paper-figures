"""Free surface stored by the finite-element code at a given r_j: the frames of fig05-no-surface-tension/data/interfaces.csv.

Usage: python surface_at.py RUN/profiles SIGMA_OVER_SIGMA0 R_J > rows.csv
Each profile is a text file whose first line is '# ' and a JSON record with r_j, z_b, tau and reason. The profile stored on purpose ("landed") at the nearest r_j is taken.
Kept: r <= 4.05 r_j and z_b - r_j <= z <= z_b + 6 r_j. Raw nodes; for the figure those within r_j/2000 of a straight line between their neighbours were left out later (that script is missing).
"""
import json
import sys
from pathlib import Path

import numpy as np

folder, sigma, target = Path(sys.argv[1]), sys.argv[2], float(sys.argv[3])
found = []
for path in folder.glob("*.txt"):
    with open(path) as handle:
        head = json.loads(handle.readline()[2:])
    if head.get("r_j") and head.get("reason") == "landed":
        found.append((abs(np.log(head["r_j"] / target)), str(path), head))
miss, path, head = min(found, key=lambda f: f[0])
if miss > .002:
    sys.exit(f"no surface stored within 0.2 % of r_j = {target:g}")
r, z = np.loadtxt(path)[:, 1:3].T
r_j, z_b = head["r_j"], head["z_b"]
keep = np.flatnonzero((r <= 4.05 * r_j) & (z >= z_b - r_j) & (z <= z_b + 6 * r_j))
piece = 1 + np.r_[0, np.cumsum(np.diff(keep) > 1)]
print("sigma_over_sigma0,r_j_target,r_j,z_b,tau,piece,r,z")
for k, n in zip(keep, piece):
    print(f"{sigma},{target:g},{r_j:.7g},{z_b:.7f},{head['tau']:.6g},{n},{r[k]:.7g},{z[k]:.7f}")
