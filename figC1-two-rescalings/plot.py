"""Fig. C1: the interfaces at Oh = 0.030 before (a-c) and after (d-f) closure, as computed (a,d), over |tau|^(2/3) (b,e) and over |tau|^alpha, alpha = 0.606 (c,f)."""
import sys
from pathlib import Path

import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.ticker import FixedLocator

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import collapse as co    # noqa: E402
import style    # noqa: E402
from shared import PLAIN, rows    # noqa: E402

POWER = {"b": 2 / 3, "c": .606, "e": 2 / 3, "f": .606}
STORED = .607                                    # exponent with which (c,f) are stored in data/interfaces.csv
W, GAP, FOOT = 30., 14., 20.
H = W * 1.13
LEFTS = 11.5, 11.5 + W + 13.2, 11.5 + 2 * W + 25.2
SEGMENTS = {}
for r in rows(HERE / "data/interfaces.csv"):
    tau, *ends = (float(r[k]) for k in ("tau_abs", "x1", "y1", "x2", "y2"))
    unit = tau ** (STORED - POWER[r["panel"]]) if r["panel"] in "cf" else 1
    SEGMENTS.setdefault(r["panel"], []).append([tau, *(unit * x for x in ends)])
FRAMES = {phase: [r for r in rows(HERE / "data/frames.csv") if r["phase"] == phase] for phase in ("before", "after")}


def prefactor(panel, phase):
    """Geometric mean of the measured length over |tau|^p: the axes are this much wider than those of Fig. 3."""
    tau, length = (np.array([float(f[k]) for f in FRAMES[phase]]) for k in ("tau_abs", "length"))
    return np.exp(np.log(length / tau ** POWER[panel]).mean())


def dots(ax, phase, seg):
    """The corner before closure and the jet base after it."""
    for f in FRAMES[phase]:
        tau, r = float(f["tau_abs"]), float(f["length"])
        near = seg[abs(seg[:, 0] / tau - 1) < .01][:, 1:].reshape(-1, 2)
        near = near[abs(near[:, 0] - r) < .004]
        if phase == "after":
            z = near[:, 1].min()
        elif f["z_corner"]:
            z = float(f["z_corner"])
        else:
            low = near[near[:, 1] < near[:, 1].min() + .012]
            z = np.interp(r, *low[np.argsort(low[:, 0])].T)
        ax.plot(r, z, ls="None", marker="o", ms=1.6, mfc=co.colour(tau), mec=style.INK, mew=.4, zorder=5)


fig = style.figure(FOOT + 2 * H + GAP + 5)
for k, name in enumerate("abcdef"):
    phase = "before" if k < 3 else "after"
    ax = style.axes_mm(fig, LEFTS[k % 3], FOOT + (1 - k // 3) * (H + GAP), W, H)
    seg = np.array(SEGMENTS[name])
    ax.add_collection(LineCollection(seg[:, 1:].reshape(-1, 2, 2), colors=[co.colour(t) for t in seg[:, 0]], linewidths=style.LW_THIN, capstyle="round"))
    half, (low, high) = co.SCALED[phase] if name in POWER else co.UNSCALED
    unit = prefactor(name, phase) if name in POWER else 1
    ax.set(xlim=(-half * unit, half * unit), ylim=(low * unit, high * unit))
    if name in POWER:
        law = r"|\tau|^{2/3}" if POWER[name] == 2 / 3 else r"|\tau|^{\alpha_\mathrm{th}}"
        origin = "z_n" if phase == "before" else "z_b"
        ax.set(xlabel=f"$r/{law}$", ylabel=f"$(z-{origin})/{law}$")
        ax.xaxis.set_major_locator(FixedLocator([-5, 0, 5]))
        ax.yaxis.set_major_locator(FixedLocator(np.arange(0, 60, 5)))
    else:
        ax.set(xlabel="$r$", ylabel="$z$")
        ax.xaxis.set_major_locator(FixedLocator([-.2, 0, .2]))
        ax.yaxis.set_major_locator(FixedLocator([-1.7, -1.6, -1.5, -1.4, -1.3]))
        dots(ax, phase, seg)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(PLAIN)
    style.style_axes(ax)
    style.panel(ax, name)
co.colour_bar(fig, 45, 9.4, 45)
style.save(fig, HERE.name)
