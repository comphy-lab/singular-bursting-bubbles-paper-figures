"""Is there a neck in the cavity wall before closure? Usage: neck.py FACET_DIR. Writes data/neck.csv (the frames F3 can use).

The open surface is walked, facet by facet, from the wall down to the axis (profiles.walk). A neck is a local minimum of the wall
radius with the wall bulging out again below it, above the cavity floor. The radius is averaged over MEAN facets, the minimum and the
bulge must lie at least FACETS facets apart, so that a step between neighbouring facets cannot count or hide a neck, and
depth = (largest radius below - r_n)/r_n must reach DEPTH. Frames without a neck give at most 0.0006.
r_n, z_n: vertex of a parabola r(z) through the facets within .3 r_n of the lowest one.
r_c: radius of the cavity at the fixed height z_c where the run closes, defined in every frame.
How the neck closes: neck_closing.py.
"""
import sys
from multiprocessing import Pool

import numpy as np

from common import DATA
from profiles import RUNS, crossings, load, walk

FACETS, MEAN, DEPTH = 8, 5, .001


def surface(seg, z_c):
    """Walked surface (r, z) that reaches the axis."""
    seg = seg[(seg[..., 1].max(1) < .6) & (abs(seg[..., 0] - z_c).max(1) < .6)]
    size = np.linalg.norm(seg[:, 0] - seg[:, 1], axis=1).max()
    for top in np.arange(.45, .2, -.02):
        line = walk(seg, z_c + top)
        if line[-1, 0] < 3 * size:
            return seg, line
    raise AssertionError("the walk does not reach the axis")


def neck(line):
    """r_n, z_n, depth and the number of facets between the minimum and the bulge below it; r_n is nan without a neck."""
    r, z = line.T
    mean = np.convolve(r, np.ones(MEAN) / MEAN, "valid")
    rise = mean[FACETS:] - np.minimum.accumulate(mean)[:-FACETS]
    k = mean[:rise.argmax() + 1].argmin()
    low, depth = rise.argmax() + FACETS, rise.max() / mean[k]
    if depth < DEPTH:
        return np.nan, np.nan, depth, low - k
    half, count = MEAN // 2, low - k
    low, k = low + half, max(k, 0) + r[k:k + MEAN].argmin()
    near = abs(z - z[k]) < .3 * r[k]
    near[low + 1:] = False
    a, b, c = np.polyfit(z[near] - z[k], r[near], 2) if near.sum() >= 6 else (0, 0, r[k])
    x = -b / (2 * a) if a > 0 and abs(b) < .6 * a * r[k] else 0.
    return c + b * x + a * x * x, z[k] + x, depth, count


def one(job):
    folder, run = job
    rows = []
    for tau, seg in load(folder, run):
        if tau < 0:
            seg, line = surface(seg, RUNS[run][2])
            r_c = crossings(seg, RUNS[run][2]).max()
            rows.append((tau, *neck(line), r_c, line[-1, 1]))
    return run, np.array(rows)


if __name__ == "__main__":
    with Pool(4) as pool:
        got = pool.map(one, [(sys.argv[1], run) for run in RUNS])
    with open(DATA / "neck.csv", "w") as out:
        out.write("Oh,run,tau,neck,r_n,z_n,depth_percent,facets,r_c,r_n_over_r_c,z_floor\n")
        for run, a in got:
            for tau, r, z, depth, n, r_c, floor in a:
                has = np.isfinite(r)
                out.write(f"{RUNS[run][0]},{run},{tau:.3e},{'yes' if has else 'no'}," + (f"{r:.5f},{z:.4f}" if has else ",") +
                          f",{100 * depth:.2f},{n:.0f},{r_c:.5f}," + (f"{r / r_c:.3f}" if has else "") + f",{floor:.4f}\n")
    print((DATA / "neck.csv").read_text())
