"""Raw interface facets of one run as profiles. Used by fig3.py."""
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

import wall_cone

RUNS = {run: wall_cone.T0[run] for run in ("oh0.025-b", "oh0.030-b", "oh0.035-a")}   # Oh, closure time, closure height

COARSE = {"oh0.030-b": .4969}      # from this time on the saved frames are at level 10, about 5 cells per r_j: not used


def crossings(seg, height):
    """Radii at which the facets cut a horizontal plane."""
    z, r = seg[..., 0], seg[..., 1]
    hit = (z.min(1) <= height) & (z.max(1) > height)
    z, r = z[hit], r[hit]
    return r[:, 0] + (height - z[:, 0]) * (r[:, 1] - r[:, 0]) / (z[:, 1] - z[:, 0])


def walk(seg, height, reach=4.):
    """Facet midpoints (r, z) in order along the open surface, from the cavity wall at `height` down.

    Each step goes to the nearest facet not yet used that lies ahead, within `reach` times the longest of the last eight facets.
    Trapped bubbles and drops are separate curves and are never reached.
    """
    mid, size = seg.mean(1)[:, ::-1], np.linalg.norm(seg[:, 0] - seg[:, 1], axis=1)
    on = (seg[..., 0].min(1) <= height) & (seg[..., 0].max(1) > height) & (mid[:, 0] < 1)
    here = np.flatnonzero(on)[mid[on, 0].argmax()]
    tree, used, path, ahead = cKDTree(mid), np.zeros(len(mid), bool), [here], np.array([0., -1.])
    used[here] = True
    while True:
        cell = size[path[-8:]].max()
        near = np.array([k for k in tree.query_ball_point(mid[here], reach * cell) if not used[k]], int)
        step = mid[near] - mid[here]
        near = near[step @ ahead > 0] if len(near) else near
        if not len(near):
            return mid[path]
        here = near[np.linalg.norm(mid[near] - mid[here], axis=1).argmin()]
        used[here] = True
        path.append(here)
        back = mid[path[max(-6, -len(path))]]
        ahead = mid[here] - back


def base(line):
    """Lowest point of a walked surface, r_j and z_b, from a parabola through the facets around it."""
    r0, z0 = line[line[:, 1].argmin()]
    near = line[(abs(line[:, 0] - r0) < .4 * r0) & (line[:, 1] - z0 < .1 * r0)]
    if len(near) < 6:                # start-up: too few facets for a fit
        return r0, z0, len(near)
    a, b, c = np.polyfit(near[:, 0] - r0, near[:, 1], 2)
    return r0 - b / (2 * a), c - b * b / (4 * a), len(near)


def load(folder, run):
    """Frames of a run as (tau, facets), in order of time."""
    _, t0, _ = RUNS[run]
    files = sorted(Path(folder).glob(f"{run}_*.txt"))
    return [(float(f.stem.split("_")[1]) - t0, wall_cone.segments(f)) for f in files
            if float(f.stem.split("_")[1]) < COARSE.get(run, np.inf)]
