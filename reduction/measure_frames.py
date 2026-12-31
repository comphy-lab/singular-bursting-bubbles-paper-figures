"""Length and height of the corner (before closure) or of the jet base (after it) in saved interfaces: the columns length and z0 of fig03-collapse/data/frames.csv.

Usage: python measure_frames.py CLOSURE_TIME CLOSURE_HEIGHT FACETS_TIME.txt ...      each file name ends in _<time>.txt
The corner is the point of largest curvature in the plane where the side wall turns into the floor. It is followed from the first frame on, each time to the nearest one of the same sign.
"""
import sys
from pathlib import Path

import facets
import numpy as np

t0, z_c = map(float, sys.argv[1:3])
files = sorted((float(Path(p).stem.split("_")[-1]) - t0, p) for p in sys.argv[3:])
here = None
print("phase,tau,length,z0")
for tau, path in files:
    seg = facets.segments(path)
    if tau < 0:
        found = facets.corner_candidates(seg, z_c)
        here = found[0] if here is None else min((q for q in found if q[2] * here[2] > 0), key=lambda q: np.hypot(q[0] - here[0], q[1] - here[1]), default=here)
        print(f"before,{tau:.4e},{here[0]:.5f},{here[1]:.7f}")
    else:
        seg = seg[(seg[..., 1].max(1) < .6) & (abs(seg[..., 0] - z_c).max(1) < .6)]
        r_j, z_b, count = facets.base(facets.walk(seg, z_c + .45))
        print(f"after,{tau:.4e},{r_j:.5f},{z_b:.7f}")
