"""Fig. 3: the interface before and after closure at Oh = 0.025, 0.030 and 0.035.

(a) Before closure, as computed; dots, the corner (r_n, z_n). (b) The same about the corner, in units of r_n.
(c) After closure, as computed; dots, the jet base (r_j, z_b). (d) About the base, in units of r_j. Colour: |tau|, the time from closure.
"""
import sys
from pathlib import Path

import numpy as np
from matplotlib.collections import LineCollection

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import collapse as co    # noqa: E402
import style    # noqa: E402
from shared import PLAIN, rows    # noqa: E402

CLOSURE = {"0.025": -1.5995, "0.030": -1.5724, "0.035": -1.5605}               # height at which the neck closes
TICKS = {.3: ([-.2, 0, .2], [-1.7, -1.6, -1.5, -1.4, -1.3]), 3.2: ([-2, 0, 2], [0, 2, 4]), 5: ([-4, 0, 4], [0, 2, 4, 6])}
W, H, GAP, FOOT = 23.5, 30.1, 3.4, 19.
LEFTS = 11.2, 11.2 + W + 8.6, 11.2 + 2 * W + 19.8, 11.2 + 3 * W + 27.4


def load(oh, phase, index):
    """Frames from the largest |tau| down: tau, length, height of the corner or base, segments (z, r)."""
    segments = {}
    with open(HERE / f"data/interfaces-oh{oh}.csv") as handle:
        for line in handle:
            if line[0] not in "#t":
                tau, r1, z1, r2, z2 = line.split(",")
                segments.setdefault(tau, []).append(((float(z1), float(r1)), (float(z2), float(r2))))
    return [(float(f["tau"]), float(f["length"]), float(f["z0"]), np.array(segments[f["tau"]])) for f in index if (f["Oh"], f["phase"]) == (oh, phase)]


def draw(ax, frames, scaled, limits, phase, closure):
    for tau, length, z0, seg in frames:
        scale = length if scaled else 1.
        if phase == "before":
            seg = seg[(seg[..., 1].max(1) < 1.2 * limits[0] * scale) & (abs(seg[..., 0] - closure).max(1) < 1)]
        for sign in (-1, 1):
            ax.add_collection(LineCollection(np.stack([sign * seg[..., 1], seg[..., 0] - (z0 if scaled else 0)], -1) / scale, colors=[co.colour(tau)], linewidths=style.LW_THIN, capstyle="round"))
        if not scaled:
            ax.plot(length, z0, ls="None", marker="o", ms=1.6, mfc=co.colour(tau), mec=style.INK, mew=.4, zorder=5)
    ax.set(xlim=(-limits[0], limits[0]), ylim=limits[1])
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(PLAIN)
    style.style_axes(ax)
    ax.set(xticks=TICKS[limits[0]][0], yticks=TICKS[limits[0]][1])


index = rows(HERE / "data/frames.csv")
fig = style.figure(FOOT + 3 * H + 2 * GAP + 5)
for row, oh in enumerate(CLOSURE):
    for col, (phase, scaled) in enumerate((p, k) for p in ("before", "after") for k in (False, True)):
        ax = style.axes_mm(fig, LEFTS[col], FOOT + (2 - row) * (H + GAP), W, H)
        draw(ax, load(oh, phase, index), scaled, co.SCALED[phase] if scaled else co.UNSCALED, phase, CLOSURE[oh])
        length, origin = ("/r_n", "z_n") if phase == "before" else ("/r_j", "z_b")
        ax.set_ylabel(f"$(z-{origin}){length}$" if scaled else "$z$")
        if row == 2:
            ax.set_xlabel(f"$r{length}$" if scaled else "$r$")
        else:
            ax.tick_params(labelbottom=False)
        if row == 0:
            style.panel(ax, "abcd"[col])
        if col == 0:
            ax.text(.5, .87, f"$Oh={oh}$", transform=ax.transAxes, ha="center", va="bottom", bbox=dict(fc="white", ec="none", pad=.6, alpha=.85), zorder=9)
co.colour_bar(fig, 45, 8.6, 45)
style.save(fig, HERE.name)
