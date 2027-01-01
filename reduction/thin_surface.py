"""Leaves nodes out of a stored surface, as was done for Fig. D2(a). No node is moved.

Usage: python thin_surface.py surface.csv > thinned.csv
A node stays if a straight line between its neighbours would miss it by more than r_j/2000 (Douglas-Peucker). surface.csv is what surface_at.py writes. Fig. 5(a) has all its nodes.
"""
import csv
import sys

import numpy as np


def line(q, r_j):
    keep, todo = {0, len(q) - 1}, [(0, len(q) - 1)]
    while todo:
        a, b = todo.pop()
        if b - a < 2:
            continue
        d, v = q[b] - q[a], q[a + 1:b] - q[a]
        t = np.clip(v @ d / (d @ d), 0, 1)[:, None]
        miss = np.hypot(*(v - t * d).T)
        k = a + 1 + int(miss.argmax())
        if miss.max() > r_j / 2000:
            keep.add(k)
            todo += [(a, k), (k, b)]
    return sorted(keep)


def main():
    with open(sys.argv[1], newline="") as handle:
        rows = list(csv.DictReader(r for r in handle if r[0] != "#"))
    out = csv.DictWriter(sys.stdout, rows[0], lineterminator="\n")
    out.writeheader()
    for frame in dict.fromkeys((r["sigma_over_sigma0"], r["r_j_target"]) for r in rows):
        some = [r for r in rows if (r["sigma_over_sigma0"], r["r_j_target"]) == frame]
        q = np.array([[float(r["r"]), float(r["z"])] for r in some])
        out.writerows(some[k] for k in line(q, float(some[0]["r_j"])))


if __name__ == "__main__":
    main()
