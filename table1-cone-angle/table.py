"""Table 1: semiangle of the cone near the axis and the exponent alpha(beta) that follows from it.

data/cone-fits.csv holds the fits in single frames. The angle at closure and at tau = 1e-4 is interpolated in time between frames, for the range 0.009 <= r <= 0.05; the range in r is that of the three fits at closure.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import theory    # noqa: E402
from shared import columns, rows    # noqa: E402

FITS = "beta_0.009_0.05", "beta_0.009_0.025", "beta_0.02_0.05"
table, out = rows(HERE / "data/cone-fits.csv"), HERE.parent / "output" / f"{HERE.name}.csv"
out.parent.mkdir(exist_ok=True)
lines = ["Oh,beta_closure,beta_lo,beta_hi,beta_1e-4,alpha_closure,alpha_lo,alpha_hi,alpha_1e-4"]
for oh in dict.fromkeys(r["Oh"] for r in table):
    tau, *beta = columns([r for r in table if r["Oh"] == oh], "tau", *FITS).T
    closure = [np.interp(0, tau, b) for b in beta]
    angles = closure[0], min(closure), max(closure), np.interp(1e-4, tau, beta[0])
    lines.append(",".join([oh, *(f"{b:.1f}" for b in angles), *(f"{theory.alpha(b):.3f}" for b in angles)]))
out.write_text("\n".join(lines) + "\n")
