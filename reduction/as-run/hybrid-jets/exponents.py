"""alpha from the simulated jets, and the radius-time exponents. Writes data/alpha.csv and data/rate_exponents.csv.

alpha = 2/(3 - s), s = slope of ln We_j against ln r_j. Every run of consecutive valid snapshots with
r_j <= 0.025 and largest/smallest r_j >= 2 is fitted (equal weights); alpha is the median, the range is
the lowest and highest. All Basilisk runs with a curve file are pooled by Oh, whatever their
level.
"""
import csv
from pathlib import Path

import numpy as np
from common import thin
from speeds import speeds

DATA = Path(__file__).resolve().parents[1] / "data"
GROUPS = {.020: ("oh0.020-c", "oh0.020-d", "oh0.020-a", "oh0.020-b"), .025: ("oh0.025-b", "oh0.025-c", "oh0.025-a"), .027: ("oh0.027-a",), .028: ("oh0.028-a",),
          .030: ("oh0.030-d", "oh0.030-c", "oh0.030-b"), .035: ("oh0.035-a",), .040: ("oh0.040-c", "oh0.040-b"), .045: ("oh0.045-a",)}


def curve(name, only_valid=True):
    a = np.genfromtxt(DATA / "curves" / f"{name}.csv", delimiter=",", skip_header=4)
    a = a[np.argsort(a[:, 0])]
    return a[a[:, 4] == 1] if only_valid else a


def windows(r, w, top=.025, ratio=2):
    r, w = r[r <= top], w[r <= top]
    out = []
    for i in range(len(r)):
        for j in range(i + 1, len(r)):
            if r[j] >= ratio * r[i]:
                out.append(2 / (3 - np.polyfit(np.log(r[i:j + 1]), np.log(w[i:j + 1]), 1)[0]))
    return out


def rates(name, lo, hi):
    """r_j, dr_j/dt, dz_b/dt, u_j at the stored rows with lo <= r_j <= hi; differentiated before cutting (speeds.py)."""
    r, u, zd, _, rd, _ = speeds(name).T
    keep = (r >= lo) & (r <= hi)
    return r[keep], rd[keep], zd[keep], u[keep]


def speed_alpha(r, u):
    """alpha from u ~ r^(1 - 1/alpha), which needs no time origin."""
    return 1 / (1 - np.polyfit(np.log(r), np.log(u), 1)[0])


if __name__ == "__main__":
    with open(DATA / "alpha.csv", "w") as out:
        out.write("Oh,runs,alpha,alpha_lo,alpha_hi,windows,r_min,r_max\n")
        cases = [(oh, "basilisk", runs) for oh, runs in GROUPS.items()]
        for oh, solver, runs in cases:
            c = [curve(f"{solver}_{r}") for r in runs]
            a = sum((windows(x[:, 0], x[:, 1]) for x in c), [])
            r = np.concatenate([x[:, 0] for x in c])
            r = r[r <= .025]
            name = "+".join(runs)
            out.write(f"{oh},{name},{np.median(a):.4f},{min(a):.4f},{max(a):.4f},{len(a)},{r.min():.5f},{r.max():.5f}\n")
    with open(DATA / "rate_exponents.csv", "w") as out:
        out.write("Oh,run,rows,r_min,r_max,from_u_j,from_drdt,from_dzdt,from_u_minus_dzdt\n")
        for oh, runs in GROUPS.items():
            if oh > .02:
                r, rd, zd, u = rates(f"basilisk_{runs[0]}", .0044, .025)
                v = [speed_alpha(r, x) for x in (u, rd, zd, u - zd)]
                out.write(f"{oh},{runs[0]},{len(r)},{r.min():.5f},{r.max():.5f}," + ",".join(f"{x:.4f}" for x in v) + "\n")
        r, rd, zd, u = rates("hybrid_run", .0044, .025)
        k = thin(r, 40)
        out.write(f"0.03,hybrid_run,{len(k)},{r[k].min():.5f},{r[k].max():.5f}," + ",".join(f"{speed_alpha(r[k], x[k]):.4f}" for x in (u, rd, zd, u - zd)) + "\n")
    print((DATA / "alpha.csv").read_text(), (DATA / "rate_exponents.csv").read_text())
