"""Fig. A3: (a) interface, streamlines and cone at closure in the first frame with a jet, collapse with 20 cells; (b) angle between the liquid velocity and the normal to the interface against r/r_j."""
import sys
from pathlib import Path

import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.ticker import FixedLocator, NullFormatter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import shared as sh    # noqa: E402
import style    # noqa: E402
from shared import oh_colour    # noqa: E402

THREE = .025, .030, .035
LEFT, WIDE, GAP, FOOT, LOW, SPACE = 11.5, 37.6, 4., 9., 44., 14.
BOX = (-.062, .062, -.034, .09)
VALID = 10.                                          # degrees: the velocity along the wall is then below tan 10 = 18 % of that normal to it
FROM, TO = 1.5, 100.                                 # closer to the jet base the angles of Basilisk C are not resolved

lines, angle, hybrid = (sh.rows(HERE / "data" / f"{n}.csv") for n in ("streamlines", "angle-basilisk", "angle-hybrid"))
tall = WIDE * (BOX[3] - BOX[2]) / (BOX[1] - BOX[0])
foot = FOOT + LOW + SPACE
fig = style.figure(foot + tall + 5)
low = style.axes_mm(fig, LEFT, FOOT, 3 * WIDE + 2 * GAP, LOW)
low.axhline(0, color=style.INK, lw=.6, zorder=1)
for n, oh in enumerate(THREE):
    ax = style.axes_mm(fig, LEFT + n * (WIDE + GAP), foot, WIDE, tall)
    beta = sh.cone_at_closure(oh)
    s = sh.interface_near_axis(oh)
    flow = {}
    for r in lines:
        if float(r["Oh"]) == oh:
            flow.setdefault(r["line"], []).append((float(r["r"]), float(r["z"])))
    for sign in (-1, 1):
        for line in map(np.array, flow.values()):
            ax.plot(sign * line[:, 0], line[:, 1], zorder=2, color="#6F6F6F", lw=style.LW_THIN)
        ax.add_collection(LineCollection(np.stack([sign * s[..., 1], s[..., 0]], -1), colors=sh.pale(oh), linewidths=sh.WALL, capstyle="round", zorder=4))
        r = np.array([0, .057])
        ax.plot(sign * r, r / np.tan(beta), "-", color=style.INK, lw=.8, zorder=5)
    ax.text(0, .074, rf"${np.degrees(beta):.0f}^\circ$", ha="center", va="center", zorder=6)
    ax.set(xlim=BOX[:2], ylim=BOX[2:], xlabel="$r$")
    ax.xaxis.set_major_locator(FixedLocator([-.05, 0, .05]))
    ax.yaxis.set_major_locator(FixedLocator([0, .05]))
    ax.xaxis.set_major_formatter(sh.PLAIN)
    ax.yaxis.set_major_formatter(sh.PLAIN)
    style.style_axes(ax)
    if n:
        ax.tick_params(labelleft=False)
    else:
        ax.set_ylabel(r"$z'-\ell_0$")
        style.panel(ax, "a")
    tau = sh.cones()[oh]["tau_first_jet"]
    ax.annotate(rf"$Oh={oh:.3f}$, $10^5\tau={1e5 * tau:.1f}$", (1, 1), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points", ha="right", va="baseline", annotation_clip=False)
    a, h = (sh.columns([r for r in t if float(r["Oh"]) == oh], "r_over_r_j", "angle_degrees") for t in (angle, hybrid))
    a = a[a[:, 0] >= FROM]
    x = np.geomspace(max(FROM, a[0, 0]), min(TO, a[-1, 0]), 24)
    shape, size = sh.SHAPE[oh]
    low.plot(x, np.interp(np.log(x), np.log(a[:, 0]), a[:, 1]), ls="none", marker=shape, ms=size, mfc="white", mec=oh_colour(oh), mew=.7, zorder=4, clip_on=False)
    low.plot(*h.T, "-", color=oh_colour(oh), lw=1.2, zorder=3)
low.axhspan(-VALID, VALID, color="0.93", lw=0, zorder=0)
low.set(xscale="log", xlim=(1, TO), ylim=(-20, 10), xlabel="$r/r_j$", ylabel="angle to the normal (deg.)")
low.xaxis.set_major_locator(FixedLocator([1, 2, 5, 10, 20, 50, 100]))
low.xaxis.set_major_formatter(sh.PLAIN)
low.xaxis.set_minor_formatter(NullFormatter())
low.yaxis.set_major_locator(FixedLocator([-20, -10, 0, 10]))
style.style_axes(low)
style.panel(low, "b")
k = style.Key(fig, LEFT + 9, FOOT, 40, 16)
oh_x, basilisk_x, hybrid_x = 4., 18.5, 33.
for x, word in ((oh_x, "$Oh$"), (basilisk_x, r"{\scshape Basilisk C}"), (hybrid_x, "hybrid")):
    k.ax.text(x, 12.3, word, ha="center", va="center")
for n, oh in enumerate(THREE):
    y = 9. - 3.3 * n
    k.ax.text(oh_x, y, f"${oh:.3f}$", ha="center", va="center")
    k.ax.plot(basilisk_x, y, ls="none", marker=sh.SHAPE[oh][0], ms=sh.SHAPE[oh][1], mfc="white", mec=oh_colour(oh), mew=.7)
    k.ax.plot([hybrid_x - 4, hybrid_x + 4], [y, y], "-", color=oh_colour(oh), lw=1.2)
style.save(fig, HERE.name)
