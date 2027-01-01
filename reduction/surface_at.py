"""Free surface stored by the finite-element code at a given r_j: the frames of Figs. 5(a) and D2(a).

Usage: python surface_at.py RUN SIGMA_OVER_SIGMA0 R_J [--near R] > rows.csv
RUN/profiles holds one text file per surface, whose first line is '# ' and a JSON record with r_j, z_b, tau and reason. The one stored on purpose ("landed") at the nearest r_j is taken.
--near R: the nearest one of any kind to r_j = R, within 2 %; for a jet that stored none at R_J on purpose, as all jets without gas. R_J stays the label in the file.
Kept: r <= 4.05 r_j and z_b - r_j <= z <= z_b + 6 r_j. All nodes, as Fig. 5(a) has them (tension_set.py writes its file); thin_surface.py leaves nodes out for Fig. D2(a).
"""
import json
import sys
from pathlib import Path

import numpy as np

HEAD = "sigma_over_sigma0,r_j_target,r_j,z_b,tau,piece,r,z"


def stored(parts, r_j, landed=True, miss=.002):
    """File and record of the surface nearest to r_j among the folders of a run; None if none lies within `miss`."""
    found = []
    for path in (p for folder in parts for p in sorted((Path(folder) / "profiles").glob("*.txt"))):
        with open(path) as handle:
            record = json.loads(handle.readline()[2:])
        r = record.get("r_j")
        if r and r == r and (record.get("reason") == "landed" or not landed) and abs(r / r_j - 1) < miss:
            found.append((abs(r / r_j - 1), len(found), path, record))
    return min(found)[2:] if found else None


def cropped(path, record, sigma, target):
    """The lines of one surface."""
    r, z = np.loadtxt(path)[:, 1:3].T
    r_j, z_b = record["r_j"], record["z_b"]
    keep = np.flatnonzero((r <= 4.05 * r_j) & (z >= z_b - r_j) & (z <= z_b + 6 * r_j))
    piece = 1 + np.r_[0, np.cumsum(np.diff(keep) > 1)]
    return [f"{sigma},{target:g},{r_j:.7g},{z_b:.7f},{record['tau']:.6g},{n},{r[k]:.7g},{z[k]:.7f}" for k, n in zip(keep, piece)]


if __name__ == "__main__":
    near = float(sys.argv[5]) if "--near" in sys.argv else None
    found = stored([sys.argv[1]], near, False, .02) if near else stored([sys.argv[1]], float(sys.argv[3]))
    if not found:
        sys.exit(f"no surface stored near r_j = {near or sys.argv[3]}")
    print("\n".join([HEAD, *cropped(*found, sys.argv[2], float(sys.argv[3]))]))
