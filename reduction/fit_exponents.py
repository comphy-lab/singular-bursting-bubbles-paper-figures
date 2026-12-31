"""Exponents of Fig. 4(c) from the rows of the jets in shared/, next to the drawn values of fig04-exponents/data/fitted-exponents.csv.

Usage: python fit_exponents.py
alpha = 2/(3 - s), s the slope of ln We_j over ln r_j; every interval of rows with r_j <= 0.025 that spans a factor of two or more. Printed: median, smallest, largest.
Hybrid jets: from 1.5e-3 r_m(Oh)/r_m(0.030) on. The drawn values at Oh 0.020, 0.027 and 0.045 come from every stored row of the jet, which is not in this repository; here they come from the thinned rows.
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "common"))
import shared as sh    # noqa: E402

drawn = {(r["method"], float(r["Oh"])): r for r in sh.rows(ROOT / "fig04-exponents/data/fitted-exponents.csv")}
r_m = {oh: m[0][2] for oh, m in sh.maxima().items()}
CUT = {.020: 1.16e-4, .027: 1.54e-4, .045: 6e-5}


def hybrid(oh):
    if oh in CUT:
        a = sh.columns([r for r in sh.rows(sh.SHARED / "hybrid-jets/by-cut.csv") if float(r["Oh"]) == oh and abs(float(r["cut"]) / CUT[oh] - 1) < 1e-3], "r_j", "We_j")
        a = np.unique(a, axis=0)
    else:
        a = sh.hybrid_jet(oh)
    return a[a[:, 0] >= (7.3e-3 if oh == .045 else 1.5e-3 * r_m[oh] / r_m[.030])]


def show(method, oh, alpha):
    d = drawn[method, oh]
    print(f"{method},{oh:.3f},{np.median(alpha):.4f},{min(alpha):.4f},{max(alpha):.4f},{d['alpha']},{d['alpha_lo']},{d['alpha_hi']}")


print("method,Oh,alpha,alpha_lo,alpha_hi,drawn,drawn_lo,drawn_hi")
for oh in (.020, .025, .027, .030, .035, .040, .045):
    show("hybrid", oh, sh.intervals(*hybrid(oh).T)[:, 2])
show("Basilisk C", .030, np.concatenate([sh.intervals(*a.T)[:, 2] for a in sh.basilisk_jets().values()]))
