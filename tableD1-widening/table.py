"""Table D1: how fast the jet without gas widens, without surface tension, with sigma_0 and with 8 sigma_0.

Data: shared/surface-tension/without-gas. Speed of widening dr_j/dt: slope at each row of a parabola r_j(tau) through the rows within 0.1 in ln r_j.
alpha: dr_j/dt ~ r_j^p with alpha = 1/(1 - p), fitted at 41 points even in ln r_j from 1.5e-3 to 0.025.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import shared as sh    # noqa: E402

out = HERE.parent / "output" / f"{HERE.name}.csv"
out.parent.mkdir(exist_ok=True)
SIGMA, AT, HALF = ("0", "1", "8"), (.01, .03), .1


def widening(sigma):
    r, t = sh.columns(sh.rows(sh.SHARED / f"surface-tension/without-gas/sigma-{sigma}.csv"), "r_j", "tau").T
    x = np.log(r)
    v = np.full(len(x), np.nan)
    for i, middle in enumerate(x):
        k = np.flatnonzero(abs(x - middle) <= HALF)
        if k[0] < i < k[-1] and len(k) >= 5:
            v[i] = np.polyfit(t[k] - t[i], r[k], 2)[1]
    good = np.isfinite(v)
    return lambda at: np.exp(np.interp(np.log(at), x[good], np.log(v[good])))


speed = {s: widening(s) for s in SIGMA}
grid = np.geomspace(1.5e-3, .025, 41)
alpha = [1 / (1 - np.polyfit(np.log(grid), np.log(speed[s](grid)), 1)[0]) for s in SIGMA]
lines = ["quantity,r_j," + ",".join(f"sigma/sigma_0={s}" for s in SIGMA), "alpha,0.0015 to 0.025," + ",".join(f"{a:.2f}" for a in alpha)]
lines += [f"square of the speed over that with sigma_0,{r:g}," + ",".join(f"{(speed[s](r) / speed['1'](r)) ** 2:.2f}" for s in SIGMA) for r in AT]
lines += [f"r_j (dr_j/dt)^2,{r:g}," + ",".join(f"{r * speed[s](r) ** 2:.1f}" for s in SIGMA) for r in AT]
out.write_text("\n".join(lines) + "\n")
