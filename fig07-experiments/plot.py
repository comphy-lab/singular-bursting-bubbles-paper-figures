"""Fig. 7: maximum jet velocity against film thickness: experiments of Cattaneo et al., the inertial law with alpha = 0.654 and their inertio-capillary law."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import acoustic as ac    # noqa: E402
import style    # noqa: E402

PREFACTOR, FREQUENCY = 4.6, 100e3                    # of the inertial law; of the driving, Hz


def inertial(h):
    return PREFACTOR * ac.SIGMA / ac.MU * ac.OH_C ** (-2 * (ac.ALPHA - 1) / ac.ALPHA) * (np.abs(h - ac.H_C) / ac.H_C) ** ((ac.ALPHA - 1) / ac.ALPHA)


def capillary(h):
    """Equation (6) of Cattaneo et al."""
    omega = 2 * np.pi * FREQUENCY / 2
    wavelength = 2 * np.pi * (ac.SIGMA / (ac.RHO * omega ** 2)) ** (1 / 3)
    return np.sqrt((1e-6 * h) ** 2 / (1e-6 * np.abs(h - ac.H_C)) * ac.SIGMA / ac.RHO * (2 * np.pi) ** 3 / wavelength ** 2)


fig = style.figure(9 + 56 + 2)
ax = style.axes_mm(fig, (style.WIDTH * 25.4 - 84) / 2 + 4, 9, 84, 56)
line = np.linspace(ac.H.min(), ac.H.max(), 1000)
ax.plot(ac.H, ac.V, "o", ms=3.2, mfc="#0072B2", mec="none", label="Cattaneo et al.")
ax.plot(line, capillary(line), "--", color=style.GREY, lw=style.LW_THEORY, label="inertio-capillary")
ax.plot(line, inertial(line), "-", color=style.INK, lw=style.LW_THEORY, label=r"inertial, $\alpha=0.654$")
ax.set(xlabel=r"$h$ [$\upmu$m]", ylabel=r"$V_j$ [m/s]", ylim=(0, 80))
ax.set_xticks([10, 15, 20])
ax.legend(loc="upper left", bbox_to_anchor=(0.03, 0.96), handlelength=2.1, handletextpad=0.5, labelspacing=0.35, borderaxespad=0)
style.style_axes(ax)
style.save(fig, HERE.name)
