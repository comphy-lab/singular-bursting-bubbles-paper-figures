"""Fig. D3: (v_j(sigma)/v_j(sigma_0))^2 against r_j at 0, 4 and 8 sigma_0, with gas (lines and symbols) and without (dashed). Each jet over the one with sigma_0 of its own set, interpolated at the same r_j."""
import sys
from pathlib import Path

import numpy as np
from matplotlib import colormaps
from matplotlib.colors import ListedColormap, LogNorm
from matplotlib.ticker import FixedLocator, MultipleLocator, NullFormatter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import shared as sh    # noqa: E402
import style    # noqa: E402

FIRST, AT = 7.5e-4, (.001, .002, .003, .005, .01, .02, .03)          # smallest r_j used, one and a half cut radii; r_j of the symbols
SCALE, MAP = LogNorm(.1, 10, clip=True), ListedColormap(colormaps["viridis"](np.linspace(.18, 1, 256)))
HEIGHT, FOOT, TALL, LEFT, WIDE = 70., 10., 50., 30., 78.


def colour(sigma):
    return MAP(SCALE(sigma)) if sigma else sh.NO_TENSION


def ratio(folder, sigma):
    a, on = (r[r[:, 0] >= FIRST] for r in (sh.tension_run(folder, f"{s:g}") for s in (sigma, 1)))
    a = a[(a[:, 0] >= on[0, 0]) & (a[:, 0] <= on[-1, 0])]
    return np.column_stack([a[:, 0], (a[:, 1] / sh.at_radius(on, a[:, 0])) ** 2])


fig = style.figure(HEIGHT)
ax = style.axes_mm(fig, LEFT, FOOT, WIDE, TALL)
for sigma, words, height in ((0, "$0$", .987), (4, r"$4\,\sigma_0$", 1.138), (8, r"$8\,\sigma_0$", 1.291)):
    ax.plot(*ratio("without-gas", sigma).T, "--", color=colour(sigma), lw=1.1, zorder=2, dashes=(4, 2))
    gas = ratio("with-gas", sigma)
    ax.plot(*gas.T, "-", color=colour(sigma), lw=1.4, zorder=3)
    for r in AT:
        if r <= gas[-1, 0]:
            ax.plot(r, sh.at_radius(gas, r), "o", ms=4.6, mfc=colour(sigma), mec=style.INK, mew=.42, zorder=5)
    ax.text(.00125, height, words, color=style.INK, ha="right", va="center")
ax.axhline(1, color=style.GREY, lw=.7, zorder=1)
ax.set(xscale="log", xlim=(7.5e-4, .036), ylim=(.9, 1.55), xlabel="$r_j$", ylabel=r"$(v_j(\sigma)/v_j(\sigma_0))^2$")
ax.xaxis.set_major_locator(FixedLocator([.001, .01]))
ax.xaxis.set_major_formatter(sh.PLAIN)
ax.xaxis.set_minor_formatter(NullFormatter())
ax.yaxis.set_major_locator(MultipleLocator(.1))
ax.yaxis.set_major_formatter(sh.PLAIN)
style.style_axes(ax)
k = style.Key(fig, LEFT, FOOT + TALL, WIDE, HEIGHT - FOOT - TALL)
k.line(8, 5, "with gas", color=style.INK)
k.ax.plot(8 + 3.25, 5, "o", ms=4.6, mfc=style.INK, mec=style.INK, mew=.42)
k.ax.plot([39, 46.5], [5, 5], "--", color=style.INK, lw=1.1, dashes=(4, 2))
k.text(48, 5, "without gas")
style.save(fig, HERE.name)
