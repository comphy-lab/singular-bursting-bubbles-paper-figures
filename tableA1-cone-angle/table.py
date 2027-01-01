"""Table A1: semiangle of the cone near the axis, the exponent alpha(beta) that follows from it, and the exponent fitted to the jet.

Angles: shared/walls/closure.csv, cone of the collapse from which each hybrid jet leaves, for 0.009 <= r <= 0.05 at closure and 1e-4 later; the range at closure is that of the three ranges in r.
Fitted exponent: that of Fig. 4(c); at the three Oh without a symbol there, the median over the same intervals of the stored rows. A value still to come is left empty.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import shared as sh    # noqa: E402
import theory    # noqa: E402

out = HERE.parent / "output" / f"{HERE.name}.csv"
out.parent.mkdir(exist_ok=True)
fit = {float(r["Oh"]): float(r["alpha"]) for r in sh.rows(HERE.parent / "fig04-exponents/data/fitted-exponents.csv") if r["method"] == "hybrid"}
r_m = {oh: m[0][2] for oh, m in sh.maxima().items()}
for oh, smallest in (.0325, 0), (.0375, 0), (.0425, 6.5e-5):          # at 0.0425 the jet with the larger cut is the one followed far enough
    a = sh.columns([r for r in sh.rows(sh.SHARED / "hybrid-jets/by-cut.csv") if float(r["Oh"]) == oh and float(r["cut"]) > smallest], "r_j", "We_j")
    a = np.unique(a[a[:, 0] >= 1.5e-3 * r_m[oh] / r_m[.030]], axis=0)
    fit[oh] = np.median(sh.intervals(*a.T)[:, 2])
text = lambda v, digits: f"{v:.{digits}f}" if np.isfinite(v) else ""
lines = ["Oh,beta_closure,beta_lo,beta_hi,beta_1e-4,alpha_closure,alpha_lo,alpha_hi,alpha_1e-4,alpha_fit"]
for oh, c in sh.cones().items():
    b = [c["beta_" + n] for n in sh.RANGES]
    angles = b[0], min(b), max(b), c["beta_1e-4"]
    lines.append(",".join([f"{oh:g}", *(text(x, 1) for x in angles), *(text(theory.alpha(x) if np.isfinite(x) else x, 3) for x in angles), text(fit[oh], 3)]))
out.write_text("\n".join(lines) + "\n")
