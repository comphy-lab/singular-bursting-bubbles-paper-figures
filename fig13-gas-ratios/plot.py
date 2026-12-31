"""Fig. 13: Re_j at the maximum of We_j against the gas-to-liquid ratios of (a) viscosity and (b) density.

Rows of data/re-m.csv without a value are runs still to come: open grey symbols, level with the standard gas (0.02, 1e-3) at the same Oh. Enter Re_m there and the symbol turns into data.
"""
import sys
from pathlib import Path

from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import placeholders as ph    # noqa: E402
import style    # noqa: E402
from shared import oh_colour, rows    # noqa: E402

MARK = {.020: ("<", 7.6), .030: ("o", 5.8), .040: ("D", 3.2)}          # the first two sizes let equal values at 0.020 and 0.040 show
FOOT, TALL, LEFT, WIDE, GAP = 10., 48., 11.5, 54., 13.
CASES = [(float(r["mu_ratio"]), float(r["rho_ratio"]), float(r["Oh"]), float(r["Re_m"]) if r["Re_m"] else None) for r in rows(HERE / "data/re-m.csv")]
STANDARD = {oh: value for mu, rho, oh, value in CASES if (mu, rho) == (.02, 1e-3)}
NO_GAS = next(value for mu, rho, _, value in CASES if (mu, rho) == (0, 0))
CASES = [c for c in CASES if c[:2] not in ((.02, 1e-3), (0, 0))]

fig = style.figure(FOOT + TALL + 6)
axes = [style.axes_mm(fig, LEFT + n * (WIDE + GAP), FOOT, WIDE, TALL) for n in range(2)]
for n, (ax, ticks, letter) in enumerate(zip(axes, ((.005, .01, .02, .04), (2.5e-4, 5e-4, 1e-3, 2e-3, 4e-3)), "ab")):
    ax.axhline(NO_GAS, color=oh_colour(.030), lw=1.1, ls=":", zorder=1)
    ax.text(.03, NO_GAS + .5, "without gas", transform=ax.get_yaxis_transform(), ha="left", va="bottom")
    for mu, rho, oh, value in CASES:
        if (rho != 1e-3) != bool(n):
            continue
        shape, size = MARK[oh]
        if value is not None:
            ax.plot(rho if n else mu, value, shape, ms=size, mfc=oh_colour(oh), mec=style.INK, mew=.4, zorder=4)
        elif ph.SHOW:
            ax.plot(rho if n else mu, STANDARD[oh], zorder=3, **{**ph.OPEN, "marker": shape, "ms": size - .9})
    for oh, value in STANDARD.items():
        ax.plot((.02, 1e-3)[n], value, MARK[oh][0], ms=MARK[oh][1], mfc=oh_colour(oh), mec="white", mew=.4, zorder=5)
    if any(value is None for *_, value in CASES):
        ph.word(ax, .5, .87)
    ax.set(xscale="log", ylim=(0, 25), xlim=((.0038, .053), (1.9e-4, 5.3e-3))[n], xlabel=(r"$\mu_g/\mu_l$", r"$10^3\rho_g/\rho_l$")[n], ylabel="$Re_m$")
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _, n=n: f"${v * (1e3 if n else 1):g}$"))
    ax.yaxis.set_major_locator(FixedLocator(range(0, 26, 5)))
    style.style_axes(ax)
    style.panel(ax, letter)
k = style.Key(fig, LEFT + 2, FOOT + 3, WIDE - 4, 8)
k.text(0, 4, "$Oh$:")
for m, oh in enumerate(STANDARD):
    k.marker(9 + 14.5 * m - .4 * (m == 0), 4, f"${oh:.3f}$", marker=MARK[oh][0], ms=MARK[oh][1], mfc=oh_colour(oh))
style.save(fig, HERE.name)
