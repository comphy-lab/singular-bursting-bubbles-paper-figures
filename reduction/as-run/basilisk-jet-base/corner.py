"""The corner of the cavity wall that collapses inwards, before closure. Usage: corner.py FACET_DIR [MORE_FACET_DIRS]

Definition: (r_n, z_n) is the point of largest in-plane (meridional) curvature on the open cavity surface, followed as one corner in time.
The azimuthal curvature 1/r is not used; it would always win near the axis.

Curvature: the walked facets (profiles.walk) are fitted by r(s) and z(s), quadratic in arc length s, over a half-width w around every facet
(tricube weights); kappa > 0 where gas pokes into liquid. Three widths, w = max(FRACTION r_c, CELLS facets); the middle one is used and the range of
the three is the error bar. Every local maximum of |kappa| above WEAK/r_c is a candidate. The corner is followed forwards from the strongest candidate of the
first frame and backwards from the strongest of the last, each time to the nearest candidate of the same sign; `corner` stores both.
"""
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from common import DATA
from neck import neck, surface
from profiles import RUNS, crossings, load

FRACTION, CELLS, WEAK = (.05, .08, .12), (3., 4.5, 7.), .7


def curvature(line, w):
    """Arc length and signed in-plane curvature; nan within w of an end."""
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(line, axis=0).T))]
    kappa = np.full(len(s), np.nan)
    for i in np.flatnonzero((s > w) & (s < s[-1] - w)):
        a, b = np.searchsorted(s, (s[i] - w, s[i] + w))
        if b - a < 5:
            continue
        x = (s[a:b] - s[i]) / w
        weight = np.sqrt(np.clip(1 - abs(x) ** 3, 0, 1) ** 3)
        c = np.linalg.lstsq(np.column_stack([np.ones_like(x), x, x * x]) * weight[:, None], line[a:b] * weight[:, None], rcond=None)[0]
        (r1, z1), (r2, z2) = c[1] / w, 2 * c[2] / w ** 2
        kappa[i] = -(r1 * z2 - z1 * r2) / (r1 * r1 + z1 * z1) ** 1.5
    return s, kappa


def peaks(line, w, r_c):
    """Local maxima of |kappa|: r, z, kappa, strongest first."""
    s, kappa = curvature(line, w)
    out = []
    size = np.where(np.isfinite(kappa), abs(kappa), 0)
    for i in np.flatnonzero((size * r_c > WEAK) & (line[:, 0] < 3 * r_c)):
        a, b = np.searchsorted(s, (s[i] - w, s[i] + w))
        if size[i] < size[a:b].max():
            continue
        near = np.flatnonzero((abs(s - s[i]) < .5 * w) & (size > 0))
        x, y = 0., kappa[i]
        if len(near) >= 5:
            p = np.polyfit(s[near] - s[i], kappa[near], 2)
            if p[0] * kappa[i] < 0 and abs(p[1]) < abs(w * p[0]):
                x = -p[1] / (2 * p[0])
                y = p[2] - p[1] ** 2 / (4 * p[0])
        out.append((np.interp(s[i] + x, s, line[:, 0]), np.interp(s[i] + x, s, line[:, 1]), y))
    return sorted(out, key=lambda q: -abs(q[2]))


def one(job):
    """Candidates of one frame at the three widths, r_c and the neck minimum."""
    run, tau, seg = job
    z_c = RUNS[run][2]
    seg, line = surface(seg, z_c)
    r_c, low = crossings(seg, z_c).max(), neck(line)
    size = np.linalg.norm(seg[:, 0] - seg[:, 1], axis=1)[(seg[:, 0, 1] < 2 * r_c) & (abs(seg[:, 0, 0] - z_c) < 2 * r_c)]
    cell = np.percentile(size, 90) / 1.2
    return dict(run=run, tau=tau, r_c=r_c, cell=cell, line=line, low=low[:2],
                found=[peaks(line, max(f * r_c, n * cell), r_c) for f, n in zip(FRACTION, CELLS)])


def follow(frames):
    """Index of the followed candidate (middle width) in each frame, starting from the strongest of the first."""
    here, out = frames[0]["found"][1][0], []
    for f in frames:
        same = [k for k, q in enumerate(f["found"][1]) if q[2] * here[2] > 0]
        k = min(same, key=lambda k: np.hypot(f["found"][1][k][0] - here[0], f["found"][1][k][1] - here[1])) if same else None
        out.append(k)
        here = f["found"][1][k] if same else here
    return out


def track(folders, runs=tuple(RUNS), first=-.021):
    """Per run, the frames before closure in order of time with the corner and its error."""
    jobs = {}
    for run in runs:
        for folder in folders:
            jobs.update({(run, tau): (run, tau, seg) for tau, seg in load(folder, run) if first < tau < 0})
    with Pool(6) as pool:
        got = pool.map(one, [jobs[k] for k in sorted(jobs)], chunksize=1)
    out = {}
    for run in runs:
        frames = [g for g in got if g["run"] == run]
        ahead, back = follow(frames), follow(frames[::-1])[::-1]
        for f, i, j in zip(frames, ahead, back):
            f["index"], f["back"] = i, j
            r, z, kappa = f["found"][1][i]
            near = [min((q for q in found if q[2] * kappa > 0), key=lambda q: np.hypot(q[0] - r, q[1] - z), default=(np.nan,) * 3) for found in f["found"]]
            f.update(r_n=r, z_n=z, kappa=kappa, widths=np.array(near))
        out[run] = frames
    return out


def main():
    got = track(sys.argv[1:])
    with open(DATA / "corner.csv", "w") as out:
        out.write("Oh,run,tau,r_n,r_n_low,r_n_high,z_n,z_n_low,z_n_high,kappa_r_n,kappa_r_n_low,kappa_r_n_high,r_c,cells_per_r_n,rank,same_backwards,"
                  "second_kappa_r_c,r_min,z_min\n")
        for run, frames in got.items():
            for f in frames:
                w = f["widths"]
                k = w[:, 2] * w[:, 0]
                other = [q[2] for n, q in enumerate(f["found"][1]) if n != f["index"]]
                out.write(f"{RUNS[run][0]},{run},{f['tau']:.3e},{f['r_n']:.5f},{w[:, 0].min():.5f},{w[:, 0].max():.5f},{f['z_n']:.5f},{w[:, 1].min():.5f},"
                          f"{w[:, 1].max():.5f},{f['kappa'] * f['r_n']:.2f},{k.min():.2f},{k.max():.2f},{f['r_c']:.5f},{f['r_n'] / f['cell']:.0f},{f['index'] + 1},"
                          f"{'yes' if f['index'] == f['back'] else 'no'},{other[0] * f['r_c'] if other else 0:.2f}," +
                          (f"{f['low'][0]:.5f},{f['low'][1]:.4f}\n" if np.isfinite(f["low"][0]) else ",\n"))


if __name__ == "__main__":
    main()
