"""The prediction as a band: the cone depends on when and over which radii it is fitted, and so does alpha(beta). Three ranges of r, at closure and 1e-4 later; the line inside is the cone over 0.009 <= r <= 0.05 at closure, Oh 0.030.

`python prediction.py` prints the bands.
"""
import numpy as np
from matplotlib.ticker import FixedFormatter, FixedLocator

import cone
import shared as sh
import style
import theory

FREE = "wide-neck-1e-4", "wide-jet-1e-4", "close-jet-5e-3"          # of the jet without gas: tau = -8e-8, 2.9e-7 and 1.002e-4
BAND = style.shade(style.INK, .16)


def with_gas(oh):
    """Six angles, or none while the collapse has no cone at 1e-4."""
    c = sh.cones()[oh]
    beta = [c[k + r] for r in sh.RANGES for k in ("beta_", "beta_1e-4_")]
    return beta if np.isfinite(beta).all() else []


def without_gas():
    """{range: angle at closure and 1e-4 later} of the collapse without gas."""
    out = {}
    for name in sh.RANGES:
        lo, hi = map(float, name.split("_"))
        tau, beta = [], []
        for file in FREE:
            d = np.load(sh.SHARED.parent / f"figD1-ideal-jet/data/{file}.npz")
            foot = float(d["z_n"] if np.isfinite(d["z_n"]) else d["z_b"])
            z, r = d["seg"].reshape(-1, 2).T
            on = (r >= lo) & (r <= hi) & (z > foot) & (z < foot + .15)
            tau.append(float(d["tau"]))
            beta.append(cone.fit(r[on], z[on])[0])
        out[name] = np.interp((0, 1e-4), tau, beta)
    return out


def slope(alpha):
    """d ln We_j/d ln r_j = (3 alpha - 2)/alpha."""
    return 3 - 2 / alpha


def band(beta):
    """Smallest and largest alpha."""
    alpha = [theory.alpha(b) for b in beta]
    return min(alpha), max(alpha)


def centre():
    return theory.alpha(sh.cones()[.030]["beta_closure"])


def every_oh():
    """Oh 0.027 to 0.0425. At 0.025 the wall is curved and a straight cone misses it by up to 5 per cent."""
    return band([b for oh in sh.cones() if oh > .0255 for b in with_gas(oh)])


def at_030():
    return band(with_gas(.030))


def with_and_without_gas():
    return band([*with_gas(.030), *(b for pair in without_gas().values() for b in pair)])


def label(lo, hi):
    """Slope at closure with the two sides of its band, rounded so that the ends read as drawn."""
    mid = round(slope(centre()), 2)
    return rf"{mid:.2f}^{{+{round(slope(hi), 2) - mid:.2f}}}_{{-{mid - round(slope(lo), 2):.2f}}}"


def alpha_label(lo, hi):
    """alpha at closure with the two sides of its band."""
    mid = round(centre(), 3)
    return rf"{mid:.3f}^{{+{round(hi, 3) - mid:.3f}}}_{{-{mid - round(lo, 3):.3f}}}"


def name_prediction(ax, x, rows, ends, lo, hi):
    """Names the prediction at the left of a panel of slopes: s_th for the left axis, alpha_th for the right one, and a leader from the line at closure."""
    for y, text in zip(rows, ("prediction", rf"$s_\mathrm{{th}}={label(lo, hi)}$", rf"$\alpha_\mathrm{{th}}={alpha_label(lo, hi)}$")):
        ax.text(x, y, text, ha="left", va="center")
    ax.plot([x * 1.25] * 2, ends, "-", color=style.INK, lw=.5, zorder=2)


def right_axis(ax):
    """alpha = 2/(3 - s) on the right-hand side of a panel of slopes s."""
    low, high = ax.get_ylim()
    values = [a for a in (.50, .55, .60, .65, .70) if low <= slope(a) <= high]
    twin = ax.twinx()
    twin.set(ylim=(low, high))
    twin.yaxis.set_major_locator(FixedLocator([slope(a) for a in values]))
    twin.yaxis.set_major_formatter(FixedFormatter([f"${a:.2f}$" for a in values]))
    twin.tick_params(direction="in", length=style.TICK_LENGTH, width=style.LW_TICK, pad=style.TICK_PAD)
    ax.tick_params(right=False, which="both")
    twin.set_ylabel(r"$\alpha=2/(3-s)$", labelpad=style.LABEL_PAD)


if __name__ == "__main__":
    print(f"closure, Oh 0.030: alpha {centre():.4f}, slope {slope(centre()):.3f}")
    for case in (every_oh, at_030, with_and_without_gas):
        lo, hi = case()
        print(f"{case.__name__}: alpha {lo:.4f} to {hi:.4f}, slope {slope(lo):.3f} to {slope(hi):.3f}")
