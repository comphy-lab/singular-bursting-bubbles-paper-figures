"""Shared by Figs. 3 and C1: the colours of |tau|, their bar, and the limits of the panels."""
from matplotlib import colormaps
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LogNorm
from matplotlib.ticker import FixedLocator, NullFormatter

import style

NORM, CMAP = LogNorm(8.8e-5, 1.02e-2), colormaps["viridis"]
UNSCALED = (.3, (-1.7, -1.25))                                      # half width in r, limits in z
SCALED = {"before": (3.2, (-1, 4)), "after": (5, (-1.5, 6))}        # the same in units of the length of each frame


def colour(tau):
    return CMAP(NORM(abs(tau)))


def colour_bar(fig, left, bottom, width):
    cax = style.axes_mm(fig, left, bottom, width, 2.5)
    b = fig.colorbar(ScalarMappable(NORM, CMAP), cax=cax, orientation="horizontal")
    b.ax.xaxis.set_major_locator(FixedLocator([1e-4, 1e-3, 1e-2]))
    b.ax.xaxis.set_minor_formatter(NullFormatter())
    b.outline.set_linewidth(style.LW_SPINE)
    cax.tick_params(which="major", width=style.LW_TICK, length=style.TICK_LENGTH, pad=style.TICK_PAD)
    cax.tick_params(which="minor", width=style.LW_MINOR, length=style.MINOR_LENGTH)
    b.set_label(r"$|\tau|$")
    b.solids.set_edgecolor("face")
    b.solids.set_linewidth(style.LW_THIN)
