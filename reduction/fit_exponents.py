"""Exponents of Fig. 4(c) from the rows of the jets in shared/, next to the drawn values of fig04-exponents/data/fitted-exponents.csv.

Usage: python fit_exponents.py
alpha = 2/(3 - s), s the slope of ln We_j over ln r_j; every interval of rows with r_j <= 0.025 that spans a factor of two or more. Printed: median, smallest, largest.
Hybrid jets: from 1.5e-3 r_m(Oh)/r_m(0.030) on, with at most 40 rows per decade. At Oh 0.045 from r_j = 7.34e-3 on, the first point of Basilisk C at this Oh: the rule would start at 9.5e-3 and give 0.615 (0.612 to 0.618).
The jets at Oh 0.020, 0.027 and 0.045 are read from shared/hybrid-jets/oh*-every-row.csv. At Oh 0.028: the rows that jet had on 1 January 2027.
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "common"))
import shared as sh    # noqa: E402

drawn = {(r["method"], float(r["Oh"])): r for r in sh.rows(ROOT / "fig04-exponents/data/fitted-exponents.csv")}
r_m = {oh: m[0][2] for oh, m in sh.maxima().items()}
jet = sh.hybrid_jet(.028)
r_m[.028] = jet[jet[:, 1].argmax(), 0]                 # not in maxima.csv while the jet runs


def thin(a, per_decade=40):
    """The stored rows nearest to an even logarithmic spacing in r_j, if there are more rows than that."""
    x = np.log10(a[:, 0])
    if len(a) <= per_decade * (x[-1] - x[0]):
        return a
    return a[np.unique([abs(x - g).argmin() for g in np.arange(x[0], x[-1] + 1e-9, 1 / per_decade)])]


def hybrid(oh):
    every = oh in (.020, .027, .045)
    a = sh.columns(sh.rows(sh.SHARED / f"hybrid-jets/oh{oh:.3f}-every-row.csv"), "r_j", "We_j") if every else sh.hybrid_jet(oh)
    a = a[a[:, 0] >= (7.34e-3 if oh == .045 else 1.5e-3 * r_m[oh] / r_m[.030])]
    return thin(a[a[:, 0] <= .025]) if every else a


def show(method, oh, alpha):
    d = drawn[method, oh]
    print(f"{method},{oh:.3f},{np.median(alpha):.4f},{min(alpha):.4f},{max(alpha):.4f},{d['alpha']},{d['alpha_lo']},{d['alpha_hi']}")


print("method,Oh,alpha,alpha_lo,alpha_hi,drawn,drawn_lo,drawn_hi")
for oh in (.020, .025, .027, .028, .030, .035, .040, .045):
    show("hybrid", oh, sh.intervals(*hybrid(oh).T)[:, 2])
show("Basilisk C", .030, np.concatenate([sh.intervals(*a.T)[:, 2] for a in sh.basilisk_jets().values()]))
