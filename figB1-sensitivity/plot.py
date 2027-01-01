"""Fig. B1: hybrid jets at Oh 0.030 for three meshes of the collapse and three neck cuts. (a) r_j against time from closure, (b) We_j against r_j.

Mesh (cells per smallest radius of curvature of the interface during the collapse): strength of the colour. Cut: r_m/16 plain line, r_m/5 circles, r_m/2 squares. Finest case: heaviest line.
"""
import sys
from pathlib import Path

import numpy as np
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import prediction as pr    # noqa: E402
import shared as sh    # noqa: E402
import style    # noqa: E402
from shared import PLAIN, oh_colour, rows    # noqa: E402

MESH, CUT = (20, 15, 10), (16, 5, 2)
SHADE = {20: 1., 15: .62, 10: .38}
SHAPE = {16: None, 5: ("o", 3.5), 2: ("s", 3.1)}
FOOT, TALL, LEFT, WIDE, GAP = 36., 58., 11.5, 53.5, 14.5
FINEST = 2.6
START = 1.3e-3                                          # r_j at which the two guides of (a) start
ALPHA = pr.centre()
WE = sh.at_radius(sh.basilisk_jets()["a"], .01)         # as in Fig. 4


def power(v, _=None):
    n = round(np.log10(v))
    return rf"$10^{{{n}}}$" if abs(np.log10(v) - n) < 1e-9 else rf"${v / 10 ** np.floor(np.log10(v)):.0f}\times10^{{{int(np.floor(np.log10(v)))}}}$"


def read(name, x, y):
    """{(cells, r_m over cut): rows}, in the order of the file."""
    out = {}
    for r in rows(HERE / "data" / name):
        out.setdefault((int(r["cells"]), int(r["r_m_over_cut"])), []).append((float(r[x]), float(r[y])))
    return {case: np.array(v) for case, v in out.items()}


def look(case):
    """Line and symbol of a case."""
    mesh, cut = case
    colour = style.shade(oh_colour(.030), SHADE[mesh])
    line = dict(color=colour, lw=FINEST if case == (20, 16) else 1., ls="-", solid_capstyle="round")
    if SHAPE[cut] is None:
        return line, None
    return line, dict(ls="none", marker=SHAPE[cut][0], ms=SHAPE[cut][1], mfc="white", mec=colour, mew=.8)


def guides(a, b):
    """The prediction (solid) and 2/3 (dotted): in (b) through the same point as in Fig. 4(a), in (a) from a point above the curves."""
    tau, r = np.array([4e-6, .04]), np.array([2.3e-4, 1.4])
    for alpha, ls, colour in ((ALPHA, "-", style.INK), (2 / 3, ":", style.GREY)):
        line = dict(ls=ls, color=colour, lw=style.LW_THEORY, zorder=1.5)
        a.plot(tau, START * (tau / tau[0]) ** alpha, **line)
        b.plot(r, WE * (r / .01) ** (3 - 2 / alpha), **line | dict(zorder=10 if ls == "-" else 1.5))
    b.text(1.2, 1.12 * WE, "$r_j^{0}$", color=style.GREY, ha="right", va="bottom")
    b.text(1.2, 1.08 * WE * 40 ** (3 - 2 / ALPHA), f"$r_j^{{{3 - 2 / ALPHA:.2f}}}$", color=style.INK, ha="right", va="bottom")


def draw(ax, curves, marks):
    """marks: abscissae of the symbols; the two cuts and the three meshes take turns."""
    for case, c in curves.items():
        line, symbol = look(case)
        rank = MESH[::-1].index(case[0])
        ax.plot(*c.T, zorder=2 + rank + (.5 if case[1] == 16 else 0), **line)
        if symbol:
            at = marks[(CUT.index(case[1]) - 1 + 2 * (2 - rank))::6]
            at = at[(at >= c[0, 0]) & (at <= c[-1, 0])]
            ax.plot(at, np.exp(np.interp(np.log(at), *np.log(c).T)), zorder=6 + rank, **symbol)


def key(fig):
    k = style.Key(fig, LEFT, 0, 2 * WIDE + GAP, 25)
    x, y, step = {16: 26., 5: 58., 2: 84.}, {20: 15.2, 15: 9.4, 10: 3.6}, 5.8
    k.text(x[16] - 18, 21.4, r"$r_m/\ell_c\approx$")
    for cut in CUT:
        k.ax.text(x[cut] + 6, 21.4, f"${cut}$", ha="center", va="center")
    for mesh in MESH:
        k.ax.text(x[16] - 6.5, y[mesh], (r"$\kappa^{-1}/\Delta\approx$ " if mesh == 20 else "") + f"${mesh}$", ha="right", va="center")
        for cut in CUT:
            line, symbol = look((mesh, cut))
            k.ax.plot([x[cut], x[cut] + 12], [y[mesh]] * 2, **line)
            if symbol:
                k.ax.plot([x[cut] + 3.5, x[cut] + 8.5], [y[mesh]] * 2, **symbol)
    k.ax.add_patch(Rectangle((x[16] - 3, y[20] - 2.6), 28.5, 5.2, fill=False, ec=style.INK, lw=.9, zorder=5))
    for start, end in (((x[2] + 12, 18.7), (x[16], 18.7)), ((x[16] - 4.8, y[10] - 1.5), (x[16] - 4.8, y[20] + 1.2))):
        k.ax.annotate("", end, start, arrowprops=dict(arrowstyle="-|>", mutation_scale=6, lw=.7, color="0.45", shrinkA=0, shrinkB=0))
    k.ax.text(x[16] + 14, y[20], "finest", ha="left", va="center")
    k.line(x[2] + 15.2, y[15], rf"$\alpha_\mathrm{{th}}={ALPHA:.3f}$", color=style.INK, ls="-")
    k.line(x[2] + 15.2, y[10], r"$\alpha=2/3$", color=style.GREY, ls=":")


we, tau = read("we.csv", "r_j", "We_j"), read("radius.csv", "tau", "r_j")
fig = style.figure(FOOT + TALL + 5)
a, b = (style.axes_mm(fig, LEFT + n * (WIDE + GAP), FOOT, WIDE, TALL) for n in (0, 1))
early = style.axes_mm(fig, LEFT + 28.5, FOOT + 7.5, 23.5, 21.)
inset = style.axes_mm(fig, LEFT + WIDE + GAP + 8.2, FOOT + 7.5, 28., 29.5)
guides(a, b)
draw(a, tau, np.geomspace(3e-6, .8, 66))
draw(early, tau, np.geomspace(2.7e-6, 2.3e-5, 30))
draw(b, we, np.geomspace(3.6e-4, .95, 66))
draw(inset, we, np.geomspace(3.6e-4, 2e-3, 36))
a.set(xscale="log", yscale="log", xlim=(2e-6, 1), ylim=(2e-4, 1.5), xlabel=r"$\tau$", ylabel="$r_j$")
a.xaxis.set_major_locator(FixedLocator([1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1]))
a.yaxis.set_major_locator(FixedLocator([1e-3, 1e-2, 1e-1, 1]))
b.set(xscale="log", yscale="log", xlim=(2.3e-4, 1.4), ylim=(.2, 700), xlabel="$r_j$", ylabel="$We_j$")
b.yaxis.set_major_locator(FixedLocator([1, 10, 100]))
b.yaxis.set_major_formatter(PLAIN)
inset.set(xscale="log", xlim=(3e-4, 2.1e-3), ylim=(190, 288))
inset.xaxis.set_major_locator(FixedLocator([1e-3]))
inset.xaxis.set_major_formatter(FuncFormatter(power))
inset.yaxis.set_major_locator(FixedLocator([200, 220, 240, 260, 280]))
early.set(xscale="log", yscale="log", xlim=(2.4e-6, 2.4e-5), ylim=(2.9e-4, 1.8e-3))
early.xaxis.set_major_locator(FixedLocator([1e-5]))
early.yaxis.set_major_locator(FixedLocator([1e-3]))
for axis in (inset.xaxis, early.xaxis, early.yaxis):
    axis.set_minor_formatter(NullFormatter())
for ax in (a, b, inset, early):
    style.style_axes(ax)
style.panel(a, "a")
style.panel(b, "b")
key(fig)
style.save(fig, HERE.name)
