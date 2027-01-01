"""Fig. A1: how the cone and its exponent are measured, at Oh 0.030.

(a) Cavity at closure with the line fitted to the outer wall, and the wall near the axis with the cone there and the three ranges of the fit. (b) Semiangle against time from closure for these ranges.
(c) Exponent fitted to We_j(r_j) over every interval of r_j <= 0.025 that spans a factor of two or more, against the centre of the interval. Horizontal lines lead to the symbols of Fig. 4(c). Band: the prediction for every cone drawn in (b) between closure and 1e-4.
"""
import sys
from pathlib import Path

import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.patches import Arc, ConnectionPatch, Rectangle
from matplotlib.ticker import FixedFormatter, FixedLocator

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import shared as sh    # noqa: E402
import style    # noqa: E402
import prediction as pr    # noqa: E402
import theory    # noqa: E402

OH = .030
COLOUR, CONE = sh.oh_colour(OH), sh.cones()[OH]
FOOT, LOW, HIGH, RIGHT = 9., 42., 36., 80.
BAND = 5.4                                           # width of the band in Fig. 4(c), pt
RANGES = ((.009, .025), (0, (3.5, 1.6)), r"$0.009\leq r\leq0.025$"), ((.009, .05), "-", r"$0.009\leq r\leq0.05$"), ((.02, .05), (0, (1.2, 1.2)), r"$0.02\leq r\leq0.05$")
FROM = 1.5e-3                                        # smallest r_j in the fits to the hybrid jet


def cavity(ax, box):
    """The whole cavity, with the frame of the close-up."""
    s = sh.segments("wall-whole-0.030")[..., ::-1]
    s = s[(s[..., 0] < 1.2).all(1) & (s[..., 1] < -.15).all(1) & (s[..., 1] > -1.75).all(1)]
    beta, apex = sh.columns(sh.rows(sh.SHARED / "walls/outer-fit-0.030.csv"), "beta_deg", "z_apex")[0]
    ax.add_collection(LineCollection(s, colors=sh.pale(OH), linewidths=sh.WALL, capstyle="round", zorder=2))
    t = np.tan(np.radians(beta))
    r = np.array([.2, 1.1])
    ax.plot(r, apex + r / t, color=style.INK, lw=.9, ls=(0, (4, 2.4)), zorder=4)
    ax.plot([0, .2], apex + np.array([0, .2]) / t, color=style.INK, lw=.7, ls=":", zorder=4)
    ax.axvline(0, color=style.GREY, lw=.5, ls="-.", zorder=1)
    ax.add_patch(Rectangle((box[0], box[2]), box[1] - box[0], box[3] - box[2], fc="none", ec=style.INK, lw=.6, zorder=5))
    ax.set(xlim=(-.12, 1.2), ylim=(-1.75, -.19), xlabel="$r$", ylabel="$z'$")
    ax.xaxis.set_major_locator(FixedLocator([0, .5, 1]))
    ax.yaxis.set_major_locator(FixedLocator([-1.5, -1, -.5]))


def near(ax):
    beta = sh.cone_at_closure(OH)
    s = sh.interface_near_axis(OH)[..., ::-1]
    for sign in (-1, 1):
        ax.add_collection(LineCollection(s * (sign, 1), colors=sh.pale(OH), linewidths=sh.WALL, capstyle="round", zorder=3))
    ax.axvline(0, color=style.GREY, lw=.5, ls="-.", zorder=1)
    r = np.array([.009, .05])
    ax.axvspan(*r, color="0.92", lw=0, zorder=0)
    ax.plot(r, r / np.tan(beta), color=style.INK, lw=.9, zorder=5)
    ax.plot([0, r[0]], [0, r[0] / np.tan(beta)], color=style.INK, lw=.7, ls=":", zorder=5)
    ax.plot(0, 0, "o", ms=3, mfc="white", mec=style.INK, mew=.6, zorder=6)
    ax.text(-.0052, .0005, r"$\ell_0$", ha="right", va="center")
    ax.add_patch(Arc((0, 0), .068, .068, theta1=90 - np.degrees(beta), theta2=90, color=style.INK, lw=.6, zorder=6))
    ax.text(.0085, .042, r"$\beta$", ha="center", va="center")
    for k, (span, ls, _) in enumerate(RANGES):
        y = -.0065 - .0055 * k
        ax.plot(span, [y, y], color=COLOUR, lw=1.2, ls=ls, zorder=4)
        for x in span:
            ax.plot([x, x], [y - .0016, y + .0016], "-", color=COLOUR, lw=.7, zorder=4)
    ax.set(xlim=(-.018, .06), ylim=(-.022, .098), xlabel="$r$", ylabel=r"$z'-\ell_0$")
    ax.xaxis.set_major_locator(FixedLocator([0, .03, .06]))
    ax.xaxis.set_major_formatter(FixedFormatter(["0", "0.03", "0.06"]))
    ax.yaxis.set_major_locator(FixedLocator([0, .05]))
    ax.yaxis.set_major_formatter(FixedFormatter(["0", "0.05"]))


def in_time(ax):
    table = [r for r in sh.rows(sh.SHARED / "walls/cone-time.csv") if float(r["Oh"]) == OH]
    for (first, last), ls, _ in RANGES:
        a = sh.columns(table, "tau", f"beta_{first:g}_{last:g}")
        a = a[np.lexsort(a.T[::-1])]
        ax.plot(a[:, 0] * 1e4, a[:, 1], color=COLOUR, lw=1.1, ls=ls, zorder=3)
    lo, hi, end = CONE["beta_closure"], CONE["beta_1e-4"], 1.86
    ax.plot([end, end], [lo, hi], "-", color=style.shade(COLOUR, .22), lw=2 * BAND, solid_capstyle="butt", zorder=4)
    ax.plot([end - .17, end + .17], [lo, lo], "-", color=COLOUR, lw=1.8, solid_capstyle="butt", zorder=5)
    for tau, b in ((0, lo), (1, hi)):
        ax.plot([tau, end - .17], [b, b], "-", color=style.INK, lw=.6, zorder=2)
        ax.plot([tau, tau], [24, b], ":", color=style.GREY, lw=.8, zorder=1)
        ax.plot(tau, b, "o", ms=3.6, mfc="white", mec=style.INK, mew=.8, zorder=6)
    ax.text(1.58, lo - .8, r"figure 4(\textit{c})", ha="center", va="top")
    ax.set(xlim=(-.8, 2.1), ylim=(24, 48), xlabel=r"$10^4\tau$", ylabel=r"$\beta$ (degrees)")
    ax.xaxis.set_major_locator(FixedLocator([0, 1, 2]))
    ax.yaxis.set_major_locator(FixedLocator([25, 30, 35, 40, 45]))
    right = ax.twinx()
    values = .60, .61, .62, .63, .64, .65, .66
    grid = np.linspace(24, 48, 400)
    right.set(ylim=ax.get_ylim())
    right.yaxis.set_major_locator(FixedLocator(np.interp(values, [theory.alpha(b) for b in grid], grid)))
    right.yaxis.set_major_formatter(FixedFormatter([f"${v:.2f}$" for v in values]))
    right.set_ylabel(r"$\alpha_\mathrm{th}$", labelpad=style.LABEL_PAD)
    right.tick_params(direction="in", length=style.TICK_LENGTH, width=style.LW_TICK, pad=style.TICK_PAD)


def fits(ax):
    r_m = sh.maxima()[OH][0][2]
    jet = sh.hybrid_jet(OH)
    hybrid = sh.intervals(*jet[jet[:, 0] >= FROM].T)
    basilisk = np.vstack([sh.intervals(*run.T) for run in sh.basilisk_jets().values()])
    span = .553, .632
    filled, open_ = dict(mfc=style.shade(COLOUR, .55), mec="none"), dict(mfc="none", mec=COLOUR, mew=.35)
    for data, look in ((hybrid, dict(marker="D", ms=1.7, **filled)), (basilisk, dict(marker="o", ms=2., **open_))):
        ax.plot(np.sqrt(data[:, 0] * data[:, 1]) / r_m, data[:, 2], ls="none", zorder=3, **look)
    for data, x, mark, gap in ((hybrid, 35., sh.hybrid_mark, ()), (basilisk, 48.5, sh.basilisk_mark, (.88 / LOW * (span[1] - span[0]),))):
        centre, alpha = np.sqrt(data[:, 0] * data[:, 1]) / r_m, data[:, 2]
        lo, mid, hi = alpha.min(), np.median(alpha), alpha.max()
        mark(ax, x, mid, lo, hi, COLOUR, *gap)
        for level, lw in ((lo, .4), (mid, .8), (hi, .4)):
            ax.plot([centre[abs(alpha - level).argmin()], x], [level, level], color=COLOUR, lw=lw, ls=(0, (3, 1.6)) if gap else "-", zorder=2)
    for y, text, look in ((.5642, "hybrid", dict(marker="D", ms=4.7, mfc=style.shade(COLOUR, .55), mew=.6)), (.558, r"{\scshape Basilisk C}", dict(marker="o", ms=4.6, mfc="none", mew=1.1))):
        ax.plot(2.23, y, ls="none", mec=COLOUR, zorder=5, **look)
        ax.text(2.55, y, text, ha="left", va="center")
    ax.axhspan(*pr.at_030(), color=pr.BAND, lw=0, zorder=0)
    ax.axhline(pr.centre(), ls="-", color=style.INK, lw=.7, zorder=1)
    ax.text(62, .6225, r"prediction $\alpha_\mathrm{th}$", ha="right", va="center")
    ax.text(40.7, .5685, r"figure 4(\textit{c})", ha="center", va="top")
    ax.set(xscale="log", xlim=(1.87, 64), ylim=span, xlabel="$r_j/r_m$", ylabel=r"$\alpha_\mathrm{fit}$")
    sh.ticks(ax.xaxis, [2, 5, 10, 20, 50])
    ax.yaxis.set_major_locator(FixedLocator([.56, .58, .60, .62]))


def key(fig, top):
    k = style.Key(fig, RIGHT + 3, top, 50, HIGH)
    y = HIGH - 4
    k.ax.plot([0, 6.5], [y, y], "-", color=sh.pale(OH), lw=sh.WALL)
    k.text(8, y, "interface, $Oh=0.030$")
    k.ax.plot([0, 6.5], [y - 4.6] * 2, "-", color=style.INK, lw=.9)
    k.text(8, y - 4.6, r"cone near the axis, $30.6^\circ$")
    k.ax.plot([0, 6.5], [y - 9.2] * 2, color=style.INK, lw=.9, ls=(0, (4, 2.4)))
    k.text(8, y - 9.2, r"outer wall, $38.0^\circ$")
    k.text(0, y - 16, "range of the fit, (\\textit{a,b})")
    for m, (_, ls, text) in enumerate(RANGES):
        k.ax.plot([0, 6.5], [y - 20.6 - 4.6 * m] * 2, color=COLOUR, lw=1.2, ls=ls)
        k.text(8, y - 20.6 - 4.6 * m, text)


top = FOOT + LOW + 15
fig = style.figure(top + HIGH + 5)
a = style.axes_mm(fig, 11.5, top, HIGH * 1.32 / 1.56, HIGH)
n = style.axes_mm(fig, 56, top, HIGH * .078 / .120, HIGH)
b = style.axes_mm(fig, 11.5, FOOT, 44, LOW)
c = style.axes_mm(fig, RIGHT, FOOT, 54, LOW)
apex = CONE["apex_closure"]
near(n)
cavity(a, (-.018, .06, apex - .022, apex + .098))
in_time(b)
fits(c)
for ax, letter in ((a, "a"), (b, "b"), (c, "c")):
    style.style_axes(ax)
    style.panel(ax, letter)
style.style_axes(n)
b.tick_params(right=False, which="both")
for y, corner in ((apex - .022, 0), (apex + .098, 1)):
    fig.add_artist(ConnectionPatch((.06, y), (0, corner), "data", "axes fraction", axesA=a, axesB=n, color=style.INK, lw=.4, ls="-"))
key(fig, top)
style.save(fig, HERE.name)
