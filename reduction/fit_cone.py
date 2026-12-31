"""Cone fitted to the cavity wall in saved interfaces: the rows of table1-cone-angle/data/cone-fits.csv.

Usage: python fit_cone.py OH CLOSURE_TIME FOOT_HEIGHT FACETS_TIME.txt ...      each file name ends in _<time>.txt
FOOT_HEIGHT: height of the foot of the jet at closure; a trapped bubble below it is left out. The cone has a free apex and makes the largest relative radial miss as small as possible (common/cone.py).
"""
import sys
from pathlib import Path

import facets

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import cone    # noqa: E402

oh, (t0, foot) = sys.argv[1], map(float, sys.argv[2:4])
print("Oh,tau,beta_0.009_0.05,beta_0.009_0.025,beta_0.02_0.05")
for tau, path in sorted((float(Path(p).stem.split("_")[-1]) - t0, p) for p in sys.argv[4:]):
    z, r = facets.segments(path).reshape(-1, 2).T
    fits = []
    for lo, hi in ((.009, .05), (.009, .025), (.02, .05)):
        on = (r >= lo) & (r <= hi) & (z > foot) & (z < foot + .15)
        fits.append(cone.fit(r[on], z[on])[0])
    print(f"{oh},{tau:.2e}," + ",".join(f"{b:.2f}" for b in fits))
