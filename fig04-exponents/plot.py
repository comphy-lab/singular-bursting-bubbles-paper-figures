"""Fig. 4: (a) We_j and (b) Q_j against r_j, hybrid jets (lines) and Basilisk C (symbols), with the predicted laws; (c) exponents, fitted and predicted, against Oh, with the interface and the cone at three Oh."""
import sys
from pathlib import Path

import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.ticker import FixedLocator, LogLocator, NullFormatter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import placeholders as ph    # noqa: E402
import shared as sh    # noqa: E402
import style    # noqa: E402
import theory    # noqa: E402
from shared import oh_colour    # noqa: E402

W, H, TALL, LEFT, GAP, FOOT = 54., 50., 60., 11.5, 13.5, 9.
RIGHT = style.WIDTH * 25.4 - W - 2.4
FOUR = .025, .030, .035, .040
CONES = sh.cones()
ALPHA = theory.alpha(CONES[.030]["beta_closure"])
WE = sh.at_radius(sh.basilisk_jets()["a"], .01)         # both laws pass through Basilisk's We_j at r_j = 0.01 and Oh 0.030
FITTED = 1.5e-3, .025                                   # range of r_j of the fits, shaded
RANGE_GREY = ".90"
BAND, DASH = 5.4, .00049                                # width of the bands of (c) in pt, half the dash in Oh
LOW_OH, HIGH_OH = .0187, .0463


def symbols():
    out = {}
    for r in sh.rows(HERE / "data/basilisk-symbols.csv"):
        out.setdefault(float(r["Oh"]), []).append((float(r["r_j"]), float(r["We_j"])))
    return {oh: np.array(v) for oh, v in out.items()}


def curves(ax, value, edge):
    """Lines, symbols, the two laws and We_j = 1; value(r_j, We_j) is what is drawn."""
    ax.axvspan(*FITTED, color=RANGE_GREY, lw=0, zorder=0)
    for oh, points in symbols().items():
        line = sh.hybrid_jet(oh)
        marker, size = sh.SHAPE[oh]
        ax.plot(line[:, 0], value(*line.T), "-", color=oh_colour(oh), lw=1.2, zorder=3)
        ax.plot(points[:, 0], value(*points.T), ls="None", marker=marker, ms=.75 * size, mfc="white", mec=oh_colour(oh), mew=edge, zorder=4)
    r = np.geomspace(2.3e-4, 1, 60)
    for law, ls, colour in ((WE * (r / .01) ** (3 - 2 / ALPHA), "-", style.INK), (WE + 0 * r, ":", style.GREY), (1 + 0 * r, "--", style.GREY)):
        ax.plot(r, value(r, law), ls=ls, color=colour, lw=style.LW_THEORY, zorder=2)
    ax.set(xscale="log", yscale="log", xlim=(2.3e-4, 1.4), xlabel="$r_j$")


def weber(ax):
    curves(ax, lambda r, we: we, .75)
    ax.set(ylim=(.5, 1500), ylabel="$We_j$")
    ax.xaxis.set_major_locator(FixedLocator([1e-3, 1e-2, 1e-1, 1]))
    ax.xaxis.set_minor_formatter(NullFormatter())
    sh.ticks(ax.yaxis, [1, 10, 100, 1000])
    ax.text(.95, 720, sh.LAW, ha="right", va="center")
    ax.plot([.13, .13], [440, 82], "-", color=style.INK, lw=.5, zorder=2)


def flow(ax):
    curves(ax, lambda r, we: np.pi * np.sqrt(we) * r ** 1.5, .6)
    ax.set(ylim=(3e-6, 30), ylabel="$Q_j$")
    ax.xaxis.set_major_locator(LogLocator(numticks=9))
    ax.yaxis.set_major_locator(FixedLocator([1e-5, 1e-3, 1e-1, 10]))
    ax.yaxis.set_minor_locator(FixedLocator([1e-4, 1e-2, 1]))
    ax.yaxis.set_minor_formatter(NullFormatter())
    law = lambda r, s, we: np.pi * np.sqrt(we) * .01 ** 1.5 * (r / .01) ** s
    ax.text(9e-4, 2.6 * law(9e-4, 3 - 1 / ALPHA, WE), f"${3 - 1 / ALPHA:.2f}$", ha="right", va="bottom")
    ax.text(8e-4, .62 * law(8e-4, 1.5, WE), "$3/2$", ha="left", va="top")
    ax.text(5e-3, .6 * law(5e-3, 1.5, 1), "$3/2$", ha="left", va="top")


def inset(ax, oh):
    """Interface of the first frame with a jet and the cone at closure."""
    beta, _ = sh.cone_at_closure(oh)
    s = sh.interface_near_axis(oh)
    for sign in (-1, 1):
        ax.add_collection(LineCollection(np.stack([sign * s[..., 1], s[..., 0]], -1), colors=sh.pale(oh), linewidths=sh.WALL, capstyle="round"))
        r = np.array([0, .057])
        ax.plot(sign * r, r / np.tan(beta), "-", color=style.INK, lw=.75, zorder=5)
    ax.plot([0, 0], [0, .075], "-.", color=style.GREY, lw=.5)
    ax.text(0, .083, rf"${np.degrees(beta):.0f}^\circ$", ha="center", va="bottom")
    ax.set(xlim=(-.062, .062), ylim=(-.034, .09), aspect="equal")
    ax.axis("off")


def exponents(ax):
    for oh, c in CONES.items():
        lo, hi = theory.alpha(c["beta_closure"]), theory.alpha(c["beta_1e-4"])
        ax.plot([oh, oh], [lo, hi], "-", color=style.shade(oh_colour(oh), .22), lw=BAND, solid_capstyle="butt", zorder=1)
        ax.plot([oh - DASH, oh + DASH], [lo, lo], "-", color=oh_colour(oh), lw=1.5, solid_capstyle="butt", zorder=4.5)
    table = sh.rows(HERE / "data/fitted-exponents.csv")
    fits = [(r["method"], *(float(r[k]) for k in ("Oh", "alpha", "alpha_lo", "alpha_hi"))) for r in table if r["alpha"]]
    for method, oh, *values in fits:
        if method == "hybrid":
            sh.hybrid_mark(ax, oh, *values, oh_colour(oh))
    for oh in [float(r["Oh"]) for r in table if not r["alpha"]] if ph.SHOW else []:              # a run still to come: a placeholder
        ax.plot(oh, .652, marker="D", ls="none", ms=4.4, mfc="white", mec=ph.GREY, mew=.8, zorder=5)
        ax.text(oh + .0008, .652, r"\scriptsize PLACEHOLDER", ha="left", va="center", color="0.45")
    for method, oh, *values in fits:
        if method == "Basilisk C":
            sh.basilisk_mark(ax, oh, *values, oh_colour(oh), .88 / TALL * .21)
    ax.axhline(2 / 3, ls=":", color=style.GREY, lw=style.LW_THEORY, zorder=2)
    ax.text(.0222, 2 / 3 - .003, "$2/3$", ha="center", va="top")
    low, high = .565, .775
    ax.set(xlim=(LOW_OH, HIGH_OH), ylim=(low, high), xlabel="$Oh$", ylabel=r"$\alpha$")
    ax.xaxis.set_major_locator(FixedLocator([.02, .03, .04]))
    sh.ticks(ax.yaxis, [.58, .60, .62, .64, .66], "{:.2f}")
    fig, box = ax.figure, ax.get_position()
    page = fig.get_size_inches() * 25.4
    left, bottom = box.x0 * page[0], box.y0 * page[1]
    size, step = 16.6, 17.4
    up = lambda mm: low + mm / TALL * (high - low)
    for n, oh in enumerate((.025, .030, .035)):
        x0, y0 = left + 1 + n * step, bottom + TALL - size - 4.6
        inset(style.axes_mm(fig, x0, y0, size, size), oh)
        centre = (x0 + size / 2 - left) / W * (HIGH_OH - LOW_OH) + LOW_OH
        end = centre + .1 * (oh - centre)
        ax.plot([centre, end], [up(y0 - bottom - .3), up(35.2)], "-", color=oh_colour(oh), lw=.6, zorder=2)
        ax.text(end, up(34.6), f"$Oh={oh:.3f}$", color=oh_colour(oh), ha="center", va="top")


def key(fig):
    k = style.Key(fig, RIGHT, FOOT, W, TALL)
    y, row = TALL - 2.2, style.ROW * 1.08
    for n, oh in enumerate(FOUR):
        x, h = 27 * (n % 2), y - (1 + n // 2) * row
        k.ax.plot([x, x + 6.5], [h, h], "-", color=oh_colour(oh), lw=1.2)
        k.marker(x + 2.25, h, "", marker=sh.SHAPE[oh][0], ms=sh.SHAPE[oh][1], mfc="white", mec=oh_colour(oh), mew=.7)
        k.text(x + 8, h, f"$Oh={oh:.3f}$")
    k.text(0, y, "(\\textit{a,b}), lines hybrid, symbols {\\scshape Basilisk C}")
    y -= 3.9 * row
    k.ax.plot([.4, 6.1], [y, y], "-", color=RANGE_GREY, lw=7.5, solid_capstyle="butt")
    k.text(8, y, "singular range, (\\textit{a,b})")
    k.line(0, y - 1.15 * row, rf"prediction, $\alpha={ALPHA:.3f}$, (\textit{{a,b}})", color=style.INK, ls="-")
    k.line(0, y - 2.15 * row, r"$\alpha=2/3$, (\textit{a,b,c})", color=style.GREY, ls=":")
    k.line(0, y - 3.15 * row, r"$We_j=1$, (\textit{a,b})", color=style.GREY, ls="--")
    y -= 4.25 * row
    k.text(0, y, "(\\textit{c})")
    y -= row
    k.ax.plot([3.25, 3.25], [y - .2, y + 2.2], "-", color=".82", lw=BAND, solid_capstyle="butt")
    k.ax.plot([2.3, 4.2], [y - .2] * 2, "-", color="0.25", lw=1.5, solid_capstyle="butt")
    k.text(8, y, "prediction, measured cone")
    k.text(0, y - 1.2 * row, "fit to data $We_j(r_j)$")
    sh.hybrid_mark(k.ax, 3.25, y - 2.25 * row, y - 2.25 * row - 1.7, y - 2.25 * row + 1.7, "#404040")
    k.text(8, y - 2.25 * row, "hybrid")
    sh.basilisk_mark(k.ax, 3.25, y - 3.3 * row, y - 3.3 * row - 1.7, y - 3.3 * row + 1.7, "#404040", .88)
    k.text(8, y - 3.3 * row, "{\\scshape Basilisk C}")


fig = style.figure(FOOT + TALL + GAP + H + 5)
a, b = (style.axes_mm(fig, x, FOOT + TALL + GAP, W, H) for x in (LEFT, RIGHT))
c = style.axes_mm(fig, LEFT, FOOT, W, TALL)
weber(a)
flow(b)
exponents(c)
for ax, letter in zip((a, b, c), "abc"):
    style.style_axes(ax)
    style.panel(ax, letter)
key(fig)
style.save(fig, HERE.name)
