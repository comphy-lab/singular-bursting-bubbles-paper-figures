"""Fig. 14: the jet without gas ("ideal jet") at Oh 0.030.

(a) Interface, speed and streamlines: necks of radius 1e-2 and 1e-4, jets with r_j = 1e-4, 1e-2 and 0.028; close-ups of the first four below, 12 radii to each side.
(b) We_j(r_j) with and without gas; insets at r_j = 1e-3 and 5e-3. (c) Slope of (b) in a sliding window of a factor of two; horizontal lines, the slope that follows from the cone at closure.
Speed: the wide frames share the scale of Fig. 2; a close-up is over its own v_j, or before closure over the largest speed in the liquid.
"""
import sys
from pathlib import Path

import numpy as np
from matplotlib import colormaps
from matplotlib.cm import ScalarMappable
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import cone    # noqa: E402
import shared as sh    # noqa: E402
import style    # noqa: E402
import theory    # noqa: E402

FILES = HERE / "data"
FRAMES = (("i", "neck-1e-2", r"$r_n=10^{-2}$", .010407, .05), ("ii", "neck-1e-4", "$r_n=10^{-4}$", 9.925e-5, 5e-4), ("iii", "jet-1e-4", "$r_j=10^{-4}$", 1.0067e-4, 5e-4),
          ("iv", "jet-1e-2", "$r_j=10^{-2}$", .009715, .05), ("v", "jet-2.8e-2", "$r_j=0.028$", .028249, None))      # label, name, heading, radius, scale bar
INSETS = (("jet-1e-3", "$r_j=10^{-3}$", 1.0420e-3, 5e-3), ("jet-5e-3", r"$r_j=5\times10^{-3}$", .0050018, .025))
RADII, SHAPE, BASE = 12., 18.6 / 24, .36          # half width over the radius, height over width, height of the jet base in the frame
BOX = -1.72, -.82, 0., .58                        # wide frames: z from, to; r from, to
LOW, SHORT = 10., 30.                             # panel (c): foot and height
SIDE, BAR, GAP, FAN, FOOT, TALL, LEFT = 5.2, 15.2, 1.2, 4.2, LOW + SHORT + 6., 56., 11.5
NORM, OWN = Normalize(0, 50), Normalize(0, 1)
LINES = {"wide": 15, "close": 13}


def levels(d, count):
    """psi at points equally spaced along the outer edge of the liquid in the right half: bottom, then side."""
    psi, z, r = d["psi"], d["z"], d["r"]
    edge = np.concatenate([psi[0], psi[1:, -1]])
    way = np.concatenate([r - r[0], r[-1] - r[0] + z[1:] - z[0]])
    wet = np.isfinite(edge)
    here = np.linspace(way[wet][0], way[wet][-1], count + 2)[1:-1]
    return np.unique(np.interp(here, way[wet], edge[wet]))


def closeup(name, radius):
    """Stored close-up, cut to RADII radii if it is wider, and its speed scale."""
    d = {k: v for k, v in np.load(FILES / f"close-{name}.npz").items()}
    speed = float(d["v_j"]) if np.isfinite(d["v_j"]) else np.nanmax(np.hypot(d["uz"], d["ur"]))
    half = RADII * radius
    if d["r"][-1] > 1.05 * half:
        low = float(d["z_b"]) - BASE * 2 * half * SHAPE
        i, j = (d["z"] >= low) & (d["z"] <= low + 2 * half * SHAPE), d["r"] <= half
        d = {**d, **{k: d[k][np.ix_(i, j)] for k in ("uz", "ur", "psi")}, "z": d["z"][i], "r": d["r"][j]}
    if len(d["r"]) > 400:                                # every second stored pixel is enough at printed size
        d = {**d, **{k: d[k][::2, ::2] for k in ("uz", "ur", "psi")}, "z": d["z"][::2], "r": d["r"][::2]}
    step = d["r"][1] - d["r"][0]
    return d, (d["z"][0] - step / 2, d["z"][-1] + step / 2, 0., d["r"][-1] + step / 2), speed


def frame(ax, d, kind, line, box, unit=1., norm=NORM):
    z0, z1, _, r1 = box
    z, r = d["z"], d["r"]
    speed = np.hypot(d["uz"], d["ur"]) / unit
    ax.imshow(np.ma.masked_invalid(np.concatenate([speed[:, ::-1], speed], 1)), origin="lower", extent=(-r1, r1, z0, z1), cmap=colormaps["Blues"], norm=norm,
              interpolation="bilinear", zorder=0)
    span = r1
    for value in levels(d, LINES[kind]):
        drawn = ax.contour(r, z, np.ma.masked_invalid(d["psi"]), levels=[value], alpha=0)
        paths = [p for level in drawn.allsegs for p in level if len(p) > 4]
        drawn.remove()
        for path in paths:
            way = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(path, axis=0).T))])
            if way[-1] < .12 * span:
                continue
            for sign in (-1, 1):
                ax.plot(sign * path[:, 0], path[:, 1], "-", color="#6F6F6F", lw=style.LW_THIN, zorder=2)
            if way[-1] < .3 * span:
                continue
            m = np.searchsorted(way, .42 * way[-1])
            p, q = path[max(m - 2, 0)], path[min(m + 2, len(path) - 1)]
            i, j = np.abs(z - path[m, 1]).argmin(), np.abs(r - path[m, 0]).argmin()
            u = np.array([d["ur"][i, j], d["uz"][i, j]])
            if not np.isfinite(u).all():
                continue
            step = (q - p) * np.sign(np.dot(q - p, u))
            step *= .012 * span / np.hypot(*step)
            for sign in (-1, 1):
                a = path[m] * (sign, 1)
                ax.annotate("", a + step * (sign, 1), a - step * (sign, 1), arrowprops=dict(arrowstyle="-|>", mutation_scale=4.2, lw=0, color="#6F6F6F", shrinkA=0, shrinkB=0), zorder=3)
    for sign in (-1, 1):
        ax.add_collection(LineCollection(np.stack([sign * d["seg"][..., 1], d["seg"][..., 0]], -1), colors=style.INTERFACE, linewidths=line, capstyle="round", zorder=4))
    ax.set(xlim=(-r1, r1), ylim=(z0, z1), aspect="equal", xticks=[], yticks=[])
    for spine in ax.spines.values():
        spine.set(linewidth=style.LW_MINOR, color="0.6")


def scale_bar(ax, box, length, colour=style.INK):
    """Bar at the lower left of the frame, with its length in units of R."""
    digits = int(np.floor(np.log10(length) + 1e-9))
    lead = round(length / 10. ** digits, 1)
    label = f"${length:g}$" if length >= .01 else rf"${lead:g}\times10^{{{digits}}}$"
    x, wide = .05, length / (2 * box)
    ax.text(x, .055, r"\scriptsize " + label, transform=ax.transAxes, ha="left", va="bottom", color=colour, zorder=7, bbox=dict(fc="white", ec="none", alpha=.8, pad=1.))
    ax.plot([x, x + wide], [.21, .21], "-", color=colour, lw=1.4, transform=ax.transAxes, solid_capstyle="butt", zorder=7)


def draw_closeup(ax, name, radius, bar):
    d, box, unit = closeup(name, radius)
    frame(ax, d, "close", style.LW_DATA, box, unit, OWN)
    scale_bar(ax, box[3], bar)


def curves():
    table = sh.rows(FILES / "we.csv")
    return {k: np.array(sorted({(float(x["r_j"]), float(x["We_j"])) for x in table if x["curve"] == k})) for k in ("with gas", "without gas")}


def free_cone():
    """Cone of the gas-free collapse at closure, between its last open neck and its first jet."""
    out = []
    for name in ("neck-1e-4", "jet-1e-4"):
        d = np.load(FILES / f"wide-{name}.npz")
        foot = float(d["z_n"] if np.isfinite(d["z_n"]) else d["z_b"])
        z, r = d["seg"].reshape(-1, 2).T
        k = (r >= .009) & (r <= .05) & (z > foot) & (z < foot + .15)
        out.append((float(d["tau"]), cone.fit(r[k], z[k])[0]))
    return np.interp(0, *zip(*out))


colour, page_wide = sh.oh_colour(.030), style.WIDTH * 25.4
width = page_wide - SIDE - BAR
w, wn = (width - 4 * GAP) / 5, (width - 3 * GAP) / 4
h, hn = w * SHAPE, wn * SHAPE
near = FOOT + TALL + 8.5
top = near + hn + FAN
page = top + h + 5
fig = style.figure(page)
back = fig.add_axes((0, 0, 1, 1), zorder=-1)
back.set(xlim=(0, page_wide), ylim=(0, page))
back.axis("off")
z0, z1, _, r1 = BOX
fig.text(.4 / page_wide, (top + h + 4 / 72 * 25.4) / page, r"(\textit{a})", ha="left", va="baseline")
for n, (number, name, label, radius, bar) in enumerate(FRAMES):
    left = SIDE + n * (w + GAP)
    ax = style.axes_mm(fig, left, top, w, h)
    frame(ax, dict(np.load(FILES / f"wide-{name}.npz")), "wide", .9, BOX)
    ax.annotate(rf"(\textit{{{number}}}) {label}", (0, 1), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points", ha="left", va="baseline", annotation_clip=False)
    if bar is None:
        continue
    under, middle = SIDE + n * (wn + GAP), left + w / 2
    _, b, _ = closeup(name, radius)
    if b[3] > .02 * r1:
        ax.add_patch(Rectangle((-b[3], b[0]), 2 * b[3], b[1] - b[0], fill=False, ec=style.INK, lw=.6, zorder=5))
    else:                                            # the box is a point at this scale
        ax.plot(0, (b[0] + b[1]) / 2, "s", ms=2.2, mfc=style.INK, mec="none", zorder=5)
    half = b[3] / r1 * w / 2
    back.fill([middle - half, under, under + wn, middle + half], [top - .3, near + hn + .3, near + hn + .3, top - .3], color="0.93", lw=0)
    draw_closeup(style.axes_mm(fig, under, near, wn, hn), name, radius, bar)
style.colour_bar(fig, ScalarMappable(NORM, colormaps["Blues"]), SIDE + width, top, h, [10, 25, 40], r"$|\mathbf{v}|$")
style.colour_bar(fig, ScalarMappable(OWN, colormaps["Blues"]), SIDE + width, near, hn, [0, 1], r"$|\mathbf{v}|/V$")
wide = page_wide - LEFT - 1.6
ax = style.axes_mm(fig, LEFT, FOOT, wide, TALL)
jets = curves()
ax.plot(*jets["with gas"].T, "-", color=colour, lw=1.6, zorder=3)
ax.plot(*jets["without gas"].T, "--", color=colour, lw=1.6, dashes=(4, 2), zorder=4)
ax.set(xscale="log", yscale="log", xlim=(5e-5, 1.3), ylim=(.6, 2000), ylabel="$We_j$")
ideal = np.log(jets["without gas"])


def height(r):
    return np.exp(np.interp(np.log(r), *ideal.T))


for number, name, _, r, _ in FRAMES[2:]:
    ax.plot(r, height(r), "o", ms=4.4, mfc="white", mec=colour, mew=1., zorder=6)
    ax.annotate(rf"(\textit{{{number}}})", (r, height(r)), (2, 4.5), textcoords="offset points", ha="left", va="bottom")
place = lambda r, we: [m * f for m, f in zip((wide, TALL), ax.transAxes.inverted().transform(ax.transData.transform((r, we))))]
wi = 31.
for (name, label, r, bar), left in zip(INSETS, (5.5, 42.)):
    x, y = place(r, height(r))
    roof = 4.5 + wi * SHAPE
    inset = style.axes_mm(fig, LEFT + left, FOOT + 4.5, wi, wi * SHAPE)
    inset.set_zorder(5)
    draw_closeup(inset, name, r, bar)
    back.plot([LEFT + left + wi / 2, LEFT + x], [FOOT + roof + 4.6, FOOT + y], "-", color="0.45", lw=.6)
    fig.text((LEFT + left + wi / 2) / page_wide, (FOOT + roof + 1.3) / page, label, ha="center", va="baseline")
    ax.plot(r, height(r), "s", ms=4.2, mfc=colour, mec=colour, mew=.6, zorder=6)
ax.set_facecolor("none")
ax.yaxis.set_major_locator(FixedLocator([1, 10, 100, 1000]))
ax.yaxis.set_major_formatter(sh.PLAIN)
style.style_axes(ax)
style.panel(ax, "b")
ax.tick_params(labelbottom=False)
c = style.axes_mm(fig, LEFT, LOW, wide, SHORT)
c.axhline(0, ls="-", color=style.GREY, lw=.5, zorder=1)
beta = {"with gas": sh.cones()[.030]["beta_closure"], "without gas": free_cone()}
for name, jet in jets.items():
    r, y = sh.local_slope(jet)
    prediction, r_m = 3 - 2 / theory.alpha(beta[name]), jet[jet[:, 1].argmax(), 0]
    look = dict(ls="--", dashes=(4, 2)) if name == "without gas" else dict(ls="-")
    c.plot(r, y, color=colour, lw=1.6, zorder=3, **look)
    c.axhline(prediction, color=style.INK, lw=1., zorder=1, **look)
    c.plot([r_m, r_m], [0, .3], "-", color="0.45", lw=.6, zorder=1)
    c.annotate("$r_m$", (r_m, .185), (3, 0), textcoords="offset points", ha="left", va="top")
c.text(1.1, .015, "maximum of $We_j$", ha="right", va="bottom")
c.text(1.1, -.262, r"without gas, $r_j^{-0.27}$", ha="right", va="bottom")
c.text(1.1, -.31, r"with gas, $We_j\propto r_j^{-0.29}$", ha="right", va="top")
c.set(xscale="log", xlim=(5e-5, 1.3), ylim=(-1, .2), xlabel="$r_j$", ylabel=sh.SLOPE)
c.yaxis.set_major_locator(FixedLocator([-1, -.5, 0]))
style.style_axes(c)
style.panel(c, "c")
k = style.Key(fig, LEFT + wide - 32, FOOT + TALL - 13, 30, 10)
k.ax.plot([0, 6.5], [7, 7], "--", color=colour, lw=1.6, dashes=(4, 2))
k.text(8, 7, "without gas")
k.ax.plot([0, 6.5], [7 - style.ROW] * 2, "-", color=colour, lw=1.6)
k.text(8, 7 - style.ROW, "with gas")
style.save(fig, HERE.name)

