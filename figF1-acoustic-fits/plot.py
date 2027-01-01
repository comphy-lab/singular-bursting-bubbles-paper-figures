"""Fig. F1: the experiments of Fig. 7 as V_j mu/sigma against |h - h_c|/h_c, with one free prefactor for each law, least squares in ln V_j. (a) Points and laws; (b) points over each law."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import acoustic as ac    # noqa: E402
import style    # noqa: E402
from shared import ticks    # noqa: E402

W, H, LEFT, FOOT = 54., 54., 12.5, 9.
RIGHT = style.WIDTH * 25.4 - W - 2.4
U = ac.V * ac.MU / ac.SIGMA
BLUE = "#0072B2"


def fitted(a, r):
    """V_j mu/sigma of the law with exponent a and its own prefactor."""
    return ac.prefactor(a) * ac.inertial(a, r) * ac.MU / ac.SIGMA


fig = style.figure(FOOT + H + 5)
a, b = (style.axes_mm(fig, s, FOOT, W, H) for s in (LEFT, RIGHT))
r = np.geomspace(3.6e-3, .7, 50)
side = ac.H > ac.H_C
for some, face in ((~side, BLUE), (side, "white")):
    a.plot(ac.R_H[some], U[some], ls="None", marker="o", ms=3.2, mfc=face, mec=BLUE, mew=.7, zorder=4)
for alpha, ls, ink, shape in ((ac.ALPHA, "-", style.INK, "o"), (2 / 3, ":", style.GREY, "s")):
    a.plot(r, fitted(alpha, r), ls=ls, color=ink, lw=style.LW_THEORY, zorder=3)
    print(f"alpha {alpha:.3f}: C_M = {ac.prefactor(alpha):.3f}, rms of ln V_j {np.std(np.log(U / fitted(alpha, ac.R_H))):.3f}")
    b.plot(ac.R_H, U / fitted(alpha, ac.R_H), ls="None", marker=shape, ms=3, mfc=ink if ls == "-" else "white", mec=ink, mew=.6, zorder=4 if ls == "-" else 3)
a.text(.115, 1.5, r"$\alpha=0.654$", ha="left", va="center")
a.plot([.068, .102], [1.5] * 2, "-", color=style.INK, lw=style.LW_THEORY)
a.text(.115, 1.2, r"$\alpha=2/3$", ha="left", va="center")
a.plot([.068, .102], [1.2] * 2, ":", color=style.GREY, lw=style.LW_THEORY)
a.plot(.083, .96, marker="o", ms=3.2, mfc="white", mec=BLUE, mew=.7)
a.text(.115, .96, "$h>h_c$", ha="left", va="center")
b.axhline(1, color=style.INK, lw=.7, zorder=1)
a.set(xscale="log", yscale="log", xlim=(3.6e-3, .7), ylim=(.1, 2), xlabel="$r_h=|h-h_c|/h_c$", ylabel=r"$V_j\mu/\sigma$")
b.set(xscale="log", yscale="log", xlim=(3.6e-3, .7), ylim=(.45, 1.6), xlabel="$r_h=|h-h_c|/h_c$", ylabel="$V_j$ / fitted law")
ticks(a.xaxis, [.01, .1]), ticks(b.xaxis, [.01, .1]), ticks(a.yaxis, [.1, .2, .5, 1, 2]), ticks(b.yaxis, [.5, .7, 1, 1.4])
for y, label, shape, face, ink in ((.57, r"over $\alpha=0.654$", "o", style.INK, style.INK), (.505, r"over $\alpha=2/3$", "s", "white", style.GREY)):
    b.plot(.05, y, marker=shape, ms=3, mfc=face, mec=ink, mew=.6)
    b.text(.062, y, label, ha="left", va="center")
for ax, letter in ((a, "a"), (b, "b")):
    style.style_axes(ax)
    style.panel(ax, letter)
style.save(fig, HERE.name)
