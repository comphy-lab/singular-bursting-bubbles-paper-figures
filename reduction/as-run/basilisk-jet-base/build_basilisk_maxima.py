"""Maxima of We_j(r_j) of Basilisk alone for m6.py, one row for each Oh of OHS that has a table data/basilisk-fine-<Oh>.csv (build_fine.py: saved surfaces, at least 20 cells across r_j).
Usage: build_basilisk_maxima.py

Value and place: parabola in We_j against ln r_j through the rows within 3% of the highest one. Flat range: first and last row within 1% of the highest one, with their Re_j. An Oh whose rows end
before We_j has fallen by FALL per cent beyond the maximum, or start above it, has no maximum yet and is left out. Writes data/m6-basilisk-maxima.csv.
"""
import csv

import numpy as np

from common import DATA

OHS, FALL = (.025, .035, .040, .045), 1.
with open(DATA / "m6-basilisk-maxima.csv", "w") as out:
    out.write("Oh,run,level,cells_across_rj,r_j,We_j,Re_j,flat_r_j_first,flat_r_j_last,flat_Re_j_first,flat_Re_j_last,falls_percent\n")
    for oh in OHS:
        path = DATA / f"basilisk-fine-{1000 * oh:03.0f}.csv"
        if not path.exists():
            print(f"{oh:.3f}: no table")
            continue
        with open(path, newline="") as handle:
            rows = sorted(csv.DictReader(handle), key=lambda x: float(x["r_j"]))
        r, we, cells = np.array([[float(x[c]) for c in ("r_j", "We_j", "cells_across_rj")] for x in rows]).T
        i = we.argmax()
        falls = 100 * (1 - we[-1] / we[i])
        if falls < FALL or we[0] > .99 * we[i]:
            print(f"{oh:.3f} {rows[0]['run']}: no maximum within its rows (falls {falls:.1f}%)")
            continue
        fits = []
        for within in (.95, .97, .98):
            k = we >= within * we[i]
            c2, c1, c0 = np.polyfit(np.log(r[k] / r[i]), we[k], 2)
            fits.append((r[i] * np.exp(-c1 / 2 / c2), c0 - c1 ** 2 / 4 / c2, k.sum()))
        at, top, _ = fits[1]
        a, *_, b = np.flatnonzero(we >= .99 * we[i])
        re = np.sqrt(r * we) / oh
        out.write(f"{oh:g},{rows[0]['run']},{rows[0]['level']},{cells[i]:.0f},{at:.4g},{top:.4g},{np.sqrt(top * at) / oh:.4g},{r[a]:.4g},{r[b]:.4g},{re[a]:.4g},{re[b]:.4g},{falls:.1f}\n")
        print(f"{oh:.3f} {rows[0]['run']}: We_j {top:.1f} at {at:.3e}, Re_j {np.sqrt(top * at) / oh:.2f}; within 5 and 2%: {fits[0][1]:.1f} at {fits[0][0]:.3e}, {fits[2][1]:.1f} at {fits[2][0]:.3e}; within 1% {r[a]:.4g} to {r[b]:.4g}, Re_j {re[a]:.2f} to {re[b]:.2f}; next rows {r[max(a - 1, 0)]:.4g}, {r[min(b + 1, len(r) - 1)]:.4g}; falls {falls:.1f}%")
