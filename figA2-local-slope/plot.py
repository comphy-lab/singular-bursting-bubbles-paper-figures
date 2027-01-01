"""Fig. A2: slope d ln We_j / d ln r_j of eight hybrid jets, in a sliding window of a factor of two, against (a) r_j and (b) r_j/r_m. Band: the prediction for the cones of Oh 0.027 to 0.0425, line: Oh 0.030 at closure (common/prediction.py)."""
import sys
from pathlib import Path

import numpy as np
from matplotlib.ticker import FixedLocator, NullFormatter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import shared as sh    # noqa: E402
import style    # noqa: E402
import prediction as pr    # noqa: E402
from shared import oh_colour    # noqa: E402

ALL = .025, .027, .030, .0325, .035, .0375, .040, .0425
VISCOUS = 3.                                         # dotted in (b): r_j = 3 r_m
WIDE, GAP, FOOT, TALL, LEFT = 51.5, 5., 20., 50., 13.


def jet(oh):
    """Rows of one Oh. Where two cuts were followed: those of the larger cut, and of the smaller one only below its first row."""
    if oh in (.025, .030, .035, .040):
        return sh.hybrid_jet(oh)
    cuts = {}
    for r in sh.rows(sh.SHARED / "hybrid-jets/by-cut.csv"):
        if float(r["Oh"]) == oh:
            cuts.setdefault(float(r["cut"]), set()).add((float(r["r_j"]), float(r["We_j"])))
    out = np.empty((0, 2))
    for cut in sorted(cuts, reverse=True):
        a = np.array(sorted(cuts[cut]))
        out = np.vstack([a[a[:, 0] < out[0, 0]] if len(out) else a, out])
    return out


R_M = {oh: m[0][2] for oh, m in sh.maxima().items()}
LOW, HIGH = map(pr.slope, pr.every_oh())             # band of the prediction
fig = style.figure(FOOT + TALL + 5)
a, b = [style.axes_mm(fig, LEFT + n * (WIDE + GAP), FOOT, WIDE, TALL) for n in range(2)]
b.axvline(VISCOUS, ls=":", color=style.GREY, lw=.8, zorder=1)
for oh in ALL:
    r, slope = sh.local_slope(jet(oh))
    a.plot(r, slope, "-", color=oh_colour(oh), lw=1.2, zorder=3)
    b.plot(r / R_M[oh], slope, "-", color=oh_colour(oh), lw=1.2, zorder=3)
for ax in (a, b):
    ax.axhline(0, ls="-", color=style.GREY, lw=.5, zorder=1)
    ax.axhspan(LOW, HIGH, color=pr.BAND, lw=0, zorder=0)
    ax.axhline(pr.slope(pr.centre()), ls="-", color=style.INK, lw=.7, zorder=2.5)
b.text(1.28, -.9, "viscosity", ha="center", va="center")
b.text(200, .015, "maximum of $We_j$", ha="right", va="bottom")
pr.name_prediction(a, 6.2e-4, (-.53, -.655, -.785), (-.48, LOW - .01), *pr.every_oh())
for ax, letter, span, label in ((a, "a", (5e-4, .3), "$r_j$"), (b, "b", (.55, 220), "$r_j/r_m$")):
    ax.set(xscale="log", xlim=span, ylim=(-1, .15), xlabel=label)
    ax.yaxis.set_major_locator(FixedLocator([-1, -.75, -.5, -.25, 0]))
    ax.xaxis.set_minor_formatter(NullFormatter())
    style.style_axes(ax)
    style.panel(ax, letter)
b.tick_params(labelleft=False)
pr.right_axis(b)
a.set_ylabel(sh.SLOPE)
k = style.Key(fig, LEFT, 1, 2 * WIDE + GAP, 8)
k.text(6, 3.4, "$Oh$")
for n, oh in enumerate(ALL):
    x, y = 18 + 24 * (n % 4), 5.6 - 4.4 * (n // 4)
    k.ax.plot([x, x + 6.5], [y, y], "-", color=oh_colour(oh), lw=1.3)
    k.text(x + 8, y, f"${oh:.4f}$" if round(oh * 1e4) % 10 else f"${oh:.3f}$")
style.save(fig, HERE.name)
