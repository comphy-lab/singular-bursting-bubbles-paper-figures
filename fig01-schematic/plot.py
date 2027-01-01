"""Fig. 1: (a) conical cavity and emerging jet in schematic coordinates; (b) nu(beta) from P_nu(-cos beta) = 0 (theory.py) and alpha = 1/(2 - nu)."""
import math
import sys
from pathlib import Path

import numpy as np
from matplotlib.patches import Arc, FancyArrowPatch
from matplotlib.ticker import FixedFormatter, FixedLocator
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import style as s    # noqa: E402
import theory    # noqa: E402
from shared import cones, oh_colour    # noqa: E402

OURS, CONE = oh_colour(.030), cones()[.030]["beta_closure"]


def degree(ax):
    small = np.geomspace(1e-9, .02, 60)[:-1]                      # degrees; here nu = 1/(2 ln(2/beta))
    beta = np.r_[.02, np.linspace(.1, 60, 240)]
    ax.axvspan(30, 41, color=s.shade(OURS, .28), lw=0, zorder=0)
    ax.plot([49.29, 49.29, 60], [0, .5, .5], ":", color=s.GREY, lw=.8, zorder=1)
    ax.plot(np.r_[0, small, beta], np.r_[0, 1 / (2 * np.log(2 / np.radians(small))), [theory.nu(b) for b in beta]], "-", color=s.INK, lw=s.LW_DATA, zorder=3)
    ax.plot(49.29, .5, "o", ms=4, mfc="white", mec=s.INK, mew=.9, zorder=5)
    ax.plot(CONE, theory.nu(CONE), "o", ms=4, color=OURS, zorder=5)
    ax.text(47, .52, "Taylor's cone", ha="right", va="center")
    ax.text(28.6, .045, "our cavities", ha="right", va="center", color=OURS)
    ax.set(xlim=(0, 60), ylim=(0, .65), xlabel=r"$\beta$ (degrees)", ylabel=r"$\nu$")
    ax.xaxis.set_major_locator(FixedLocator([0, 15, 30, 45, 60]))
    ax.yaxis.set_major_locator(FixedLocator([0, .2, .4, .6]))
    s.style_axes(ax)
    ax.tick_params(right=False, which="both")
    right = ax.twinx()
    right.set(ylim=(0, .65), ylabel=r"$\alpha=1/(2-\nu)$")
    right.yaxis.set_major_locator(FixedLocator([2 - 1 / a for a in (.5, .55, .6, 2 / 3, .7)]))
    right.yaxis.set_major_formatter(FixedFormatter(["$0.5$", "$0.55$", "$0.6$", "$2/3$", "$0.7$"]))
    right.tick_params(direction="in", length=s.TICK_LENGTH, width=s.LW_TICK, pad=s.TICK_PAD)
    right.yaxis.labelpad = s.LABEL_PAD
    for spine in right.spines.values():
        spine.set_visible(False)


def main():
    scale, bottom, top = 11.4, -.46, 4.56  # mm per unit length, and the visible heights
    height, width = scale * (top - bottom), s.WIDTH * 25.4
    fig = s.figure(height)
    wide = 77.                                             # of the schematic, mm
    ax = s.axes_mm(fig, 0, 0, wide, height)
    ax.set(xlim=(-wide / scale / 2, wide / scale / 2), ylim=(bottom, top), aspect="equal")
    ax.set_axis_off()

    beta, theta = 38, 58
    slope = math.tan(math.radians(beta))
    red, purple = "#C23B22", "#7B3294"
    ax.plot([0, 0], [-.30, 4.55], dashes=(5, 5), lw=s.LW_THIN, color="#5F6770")
    # the wall leaves the cone with its slope, passes the jet base horizontally, and has a continuous curvature up to the top of the jet
    knots = np.array([(1.72 * slope, 1.72), (.90, 1.285), (.58, 1.18), (.385, 1.46), (.295, 1.95), (.195, 2.80), (.110, 3.60), (.055, 4.22)])
    along = np.r_[0, np.cumsum(np.hypot(*np.diff(knots, axis=0).T))]
    edge = np.hypot(slope, 1)
    pace = np.hypot(*(knots[1] - knots[0])) / along[1]
    curve = CubicSpline(along, knots, bc_type=((1, (-pace * slope / edge, -pace / edge)), (2, (0, 0))))
    wall = curve(np.linspace(0, along[-1], 800))
    base = wall[wall[:, 1].argmin()]
    for sign in (-1, 1):
        ax.plot([0, sign * 2.18 * slope], [0, 2.18], dashes=(4, 4),
                lw=s.LW_THIN, color=red, alpha=.78)
        ax.plot([sign * y * slope for y in (1.72, 4.20)], [1.72, 4.20],
                color=s.INK, solid_capstyle="round", zorder=3)
        ax.plot(sign * wall[:, 0], wall[:, 1], color=s.INK, lw=s.LW_DATA, solid_capstyle="round", zorder=3)

    def label(symbol, colour, xy):
        ax.text(*xy, f"${symbol}$", color=colour, ha="center", va="center")

    def arrow(symbol, colour, xy, end, start=(0, 0), kind="-|>"):
        ax.add_patch(FancyArrowPatch(start, end, arrowstyle=kind, color=colour, lw=.8,
                                     mutation_scale=7, shrinkA=0, shrinkB=0, zorder=5))
        label(symbol, colour, xy)

    angle = math.radians(theta)
    rose, level = "#B3548A", 1.02                    # r_j: from the axis to the jet base, the lowest point of the free surface
    ax.plot([-base[0]] * 2, [level - .07, base[1]], "-", color=rose, lw=s.LW_THIN, zorder=4)
    ax.plot(-base[0], base[1], "o", ms=2.6, color=rose, zorder=6)
    arrow("r_j", rose, (-.5 * base[0], level - .19), (0, level), (-base[0], level), "<->")
    arrow("v_j", s.INK, (.19, 1.40), (0, 1.90), (0, base[1]))     # at the height of the jet base, along the axis
    arrow("z", "#008866", (-.17, .52), (0, .74))
    arrow("r", s.INTERFACE, (1.0, -.24), (1.15, 0))
    arrow(r"\xi", "#0072B2", (2.27, 1.13), (2.45*math.sin(angle), 2.45*math.cos(angle)))
    for symbol, colour, xy, diameter, degrees in [
            (r"\beta", red, (.2, .68), .92, beta),
            (r"\theta", "#4D5B66", (.93, .80), 1.96, theta)]:
        ax.add_patch(Arc((0, 0), diameter, diameter, theta1=90-degrees, theta2=90,
                         color=colour, lw=.8, zorder=4))
        label(symbol, colour, xy)
    ax.plot(0, 0, "o", ms=2.5, color=s.INK, zorder=6)
    b = s.axes_mm(fig, 88, 9, 34, height - 14)
    degree(b)
    s.panel(b, "b")
    fig.text(0, (height - 3.6) / height, r"(\textit{a})", va="baseline", ha="left")
    s.save(fig, "fig01-schematic")


if __name__ == "__main__":
    main()
