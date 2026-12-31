"""Angle between the liquid velocity and the normal to the cavity wall in one frame: fig11-wall-flow/data/angle-basilisk.csv.

Usage: python wall_angle.py OH DUMP FACETS.txt CLOSURE_HEIGHT APEX_HEIGHT
The velocity is linear between the centres of liquid cells and read 1.5, 2.5 and 4 cells inside the liquid; a straight line through the three values gives it at the wall.
APEX_HEIGHT: apex of the cone in this frame (apex_first_jet of shared/cone-angles.csv). Positive: away from the axis.
"""
import sys

import facets
import numpy as np
from dump import leaves
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import cKDTree

DEPTH, PER, OUTER = np.array([1.5, 2.5, 4.]), 16, .6          # cells below the wall; points per factor of two in r; largest r

oh, path, surface = sys.argv[1:4]
z_c, apex = map(float, sys.argv[4:6])
seg = facets.segments(surface)
near = seg[(seg[..., 1].max(1) < .9) & (abs(seg[..., 0] - z_c).max(1) < 1.3)]
for top in np.arange(1., .3, -.04):
    try:
        line = facets.walk(near, z_c + top)
    except ValueError:
        continue
    if line[-1, 0] < .05 and line[:, 0].max() > OUTER * 1.02:
        break
else:
    sys.exit("the wall could not be followed to the jet base")
r_j, z_b, _ = facets.base(line)
foot = line[:, 1] <= z_b + 1e-9
wall = line[:np.argmax(foot)] if foot.any() else line[:line[:, 1].argmin()]
_, c = leaves(path, (min(wall[:, 1].min(), apex) - .25, wall[:, 1].max() + .1, 0, 1.2 * OUTER))
tree = cKDTree(c[:, 1::-1])
liquid = c[c[:, 3] > .999]
liquid = liquid[cKDTree(wall).query(liquid[:, 1::-1], distance_upper_bound=.05)[0] < np.maximum(12 * liquid[:, 2], .002)]
field = LinearNDInterpolator(liquid[:, 1::-1], liquid[:, 5:3:-1])
print("Oh,r_over_r_j,angle_degrees")
for r in r_j * 2 ** (np.arange(400) / PER):
    if r > OUTER:
        break
    q = wall[abs(wall[:, 0] - r).argmin()]
    h = c[tree.query(q)[1], 2]
    part = wall[np.hypot(*(wall - q).T) < 4 * h]
    if len(part) < 5:
        continue
    mid = part.mean(0)
    d = np.linalg.svd(part - mid, full_matrices=False)[2][0]
    d = d * np.sign(d[1])                                       # up the wall
    n = np.array([-d[1], d[0]])                                 # into the gas
    at = (mid + d * (r - mid[0]) / d[0] if abs(d[0]) > .1 else q) - DEPTH[:, None] * h * n
    if (c[tree.query(at)[1], 3] < .999).any():
        continue
    u = field(at)
    if np.isfinite(u).all():
        along, normal = (np.polyfit(DEPTH, u @ x, 1)[1] for x in (d, n))
        print(f"{oh},{r / r_j:.4f},{np.degrees(np.arctan2(along, normal)):.4f}")
