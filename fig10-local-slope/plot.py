"""Fig. 10: slope d ln We_j / d ln r_j of eight hybrid jets, in a sliding window of a factor of two, against (a) r_j and (b) r_j/r_m."""
import sys
from pathlib import Path

import numpy as np
from matplotlib.ticker import FixedLocator, NullFormatter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import shared as sh    # noqa: E402
import style    # noqa: E402
import theory    # noqa: E402
from shared import oh_colour    # noqa: E402

ALL = .025, .027, .030, .0325, .035, .0375, .040, .0425
VISCOUS = 3.                                         # shaded in (b): r_j up to 3 r_m
WIDE, GAP, FOOT, TALL, LEFT = 57., 5., 20., 50., 13.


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
PREDICTED = 3 - 2 / theory.alpha(sh.cones()[.030]["beta_closure"])          # slope for the cone at Oh 0.030
fig = style.figure(FOOT + TALL + 5)
a, b = [style.axes_mm(fig, LEFT + n * (WIDE + GAP), FOOT, WIDE, TALL) for n in range(2)]
b.axvspan(.1, VISCOUS, color="0.92", lw=0, zorder=0)
for oh in ALL:
    r, slope = sh.local_slope(jet(oh))
    a.plot(r, slope, "-", color=oh_colour(oh), lw=1.2, zorder=3)
    b.plot(r / R_M[oh], slope, "-", color=oh_colour(oh), lw=1.2, zorder=3)
for ax in (a, b):
    ax.axhline(0, ls="-", color=style.GREY, lw=.5, zorder=1)
    ax.axhline(PREDICTED, ls="-", color=style.INK, lw=1.2, zorder=2.5)
b.text(1.28, -.9, "viscosity", ha="center", va="center")
b.text(200, .015, "maximum of $We_j$", ha="right", va="bottom")
a.text(6.2e-4, -.62, sh.LAW, ha="left", va="center")
a.plot([1.1e-3, 1.1e-3], [-.54, PREDICTED - .015], "-", color=style.INK, lw=.5, zorder=2)
b.text(200, PREDICTED + .012, "$-0.29$", ha="right", va="bottom")
for ax, letter, span, label in ((a, "a", (5e-4, .3), "$r_j$"), (b, "b", (.55, 220), "$r_j/r_m$")):
    ax.set(xscale="log", xlim=span, ylim=(-1, .15), xlabel=label)
    ax.yaxis.set_major_locator(FixedLocator([-1, -.75, -.5, -.25, 0]))
    ax.xaxis.set_minor_formatter(NullFormatter())
    style.style_axes(ax)
    style.panel(ax, letter)
b.tick_params(labelleft=False)
a.set_ylabel(sh.SLOPE)
k = style.Key(fig, LEFT, 1, 2 * WIDE + GAP, 8)
k.text(6, 3.4, "$Oh$")
for n, oh in enumerate(ALL):
    x, y = 18 + 24 * (n % 4), 5.6 - 4.4 * (n // 4)
    k.ax.plot([x, x + 6.5], [y, y], "-", color=oh_colour(oh), lw=1.3)
    k.text(x + 8, y, f"${oh:.4f}$" if round(oh * 1e4) % 10 else f"${oh:.3f}$")
style.save(fig, HERE.name)
