"""Figs. 5 and D2: jets whose surface tension sigma was changed at the cut of the neck, at Oh 0.030.

(a) Interfaces with sigma_0 and without surface tension at equal r_j, each from its own jet base, cropped at one height in r_j.
(b) Re_j^2 against La_j, with the surface tension of the run itself. Line: all rows of the run with sigma_0. Symbols: the stored row nearest to each r_j. Dotted: constant We_j.
(c) (v_j/v_j with sigma_0)^2 against sigma/sigma_0 at equal r_j, v_j straight in ln-ln between rows. Zero has a strip of its own on each axis, behind a break.
Open symbols: the two runs with the smaller cut. In (c) they are taken over the run with sigma_0 of the same cut.
"""
import numpy as np
from matplotlib import colormaps
from matplotlib.colors import ListedColormap, LogNorm
from matplotlib.ticker import FixedLocator, LogLocator, MaxNLocator, NullFormatter, NullLocator

import shared as sh
import style
from shared import NO_TENSION, PLAIN, along, at_radius

OH = .030
LOOKS = {.001: ("o", 5.2, 2.7), .005: ("^", 6., 5.2), .01: ("s", 4.6, 4.2), .02: ("D", 4.6, 5.), .03: ("v", 6., 8.2)}      # r_j: symbol, size in (b) and the key, size in (c)
REF = .01                                            # the dotted lines go through the run with sigma_0 here
EDGE, HALO = .42, .2                                 # dark edge, and a white line outside it
UNIT = 1e3                                           # Re_j^2 is drawn in units of UNIT
LOW, HIGH = .1, 10                                   # range of sigma/sigma_0
ENDS, ZERO, BREAK = (.82 * LOW, 1.22 * HIGH), 7., 1.5
SCALE, MAP = LogNorm(LOW, HIGH), ListedColormap(colormaps["viridis"](np.linspace(.18, 1, 256)))
RING = 3.2, 2.                                       # an open symbol is this much larger than the filled one, points, in (b) and in (c)
CLEAR = 5.5                                          # from the vertical axes of (b, c) to their numbers, points
W, LEFT, SPACE = 54., 11.5, 14.5
RIGHT = style.WIDTH * 25.4 - W - 2.4
WIDER, FLOOR, TOP, ASIDE = 2., .35, 2.09, 2.8        # row (a): half width of a panel, depth below and height above the base, in r_j; space between panels, mm
WIDE = (RIGHT + W - LEFT - (len(LOOKS) - 1) * ASIDE) / len(LOOKS)
TALL = WIDE * (FLOOR + TOP) / (2 * WIDER)
H = W


def colour(sigma):
    return MAP(SCALE(sigma)) if sigma else NO_TENSION


def laplace(r, sigma):
    return sigma * r / OH ** 2


def re_squared(s):
    return (s[:, 0] * s[:, 1] / OH) ** 2 / UNIT


def reached(s, r, cover):
    """The run has gone on to cover * r, or has a row at that very r."""
    return s[0, 0] <= r and cover * r <= s[-1, 0] or np.isclose(s[:, 0], r, rtol=1e-4).any()


def symbol(ax, r, sigma, x, y, nested=False, lift=0):
    """nested: the sizes of (c), the largest r_j drawn first, so that symbols at one place lie inside one another."""
    marker, *sizes = LOOKS[r]
    for face, edge, line, order in (("white", "white", EDGE + 2 * HALO, 0), (colour(sigma), "#1A1A1A", EDGE, .01)):
        ax.plot(x, y, ls="None", marker=marker, ms=sizes[nested], mfc=face, mec=edge, mew=line, zorder=9 - 100 * r + order + lift, clip_on=False)


def ring(ax, r, sigma, x, y, nested=False):
    marker, *sizes = LOOKS[r]
    ax.plot(x, y, ls="None", marker=marker, ms=sizes[nested] + RING[nested], mfc="none", mec=colour(sigma), mew=.9, zorder=8.9 - 100 * r, clip_on=False)


def interfaces(fig, foot, table):
    """(a): to one scale in r and z, straight lines between nodes, mirrored."""
    d = sh.columns(table, "sigma_over_sigma0", "r_j_target", "z_b", "piece", "r", "z")
    axes = []
    for n, (target, (marker, size, _)) in enumerate(LOOKS.items()):
        left = LEFT + n * (WIDE + ASIDE)
        ax = style.axes_mm(fig, left, foot, WIDE, TALL)
        for sigma, width in ((1, 2.2), (0, .7)):
            here = d[(d[:, 0] == sigma) & np.isclose(d[:, 1], target, rtol=1e-6)]
            for piece in np.unique(here[:, 3]):
                p = here[here[:, 3] == piece]
                for side in (-1, 1):
                    ax.plot(side * p[:, 4], p[:, 5] - p[:, 2], "-", color=colour(sigma), lw=width, zorder=3 - sigma, solid_joinstyle="round")
        ax.set(xlim=(-WIDER * target, WIDER * target), ylim=(-FLOOR * target, TOP * target), xlabel="$r$")
        ax.xaxis.set_major_locator(FixedLocator([-target, 0, target]))
        ax.yaxis.set_major_locator(FixedLocator([0, target, 2 * target]))
        ax.xaxis.set_major_formatter(lambda v, _: "" if v < 0 else f"${v:g}$")
        style.style_axes(ax)
        ax.tick_params(axis="y", labelleft=False)
        ax.tick_params(axis="x", top=False)
        for v, down in ((0, 2.), (2 * target, 3.2)):                          # inside the frame: there is no room between the panels
            ax.annotate(f"${v:g}$", (-WIDER * target, v), xytext=(3.7, -down), textcoords="offset points", ha="left", va="center")
        head = style.Key(fig, left, foot + TALL, WIDE, 5).ax                  # symbol and words together in the middle of the panel
        text = head.text(0, 1.45, f"$r_j={target:g}$", color=style.INK, ha="left", va="baseline")
        x = (WIDE - 3 - text.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi * 25.4) / 2
        head.plot(x + .9, 2.45, ls="None", marker=marker, ms=size, mfc="white", mec=style.INK, mew=.7, clip_on=False)
        text.set_x(x + 3)
        axes.append(ax)
    axes[0].set_ylabel("$z-z_b$", labelpad=4)
    axes[0].annotate(r"(\textit{a})", (0, 1), xycoords="axes fraction", xytext=(-style.WIDTH * 72 * (LEFT - 4) / (style.WIDTH * 25.4), 4), textcoords="offset points", ha="left", va="baseline", annotation_clip=False)


def balance(ax, data, smaller, cover, up):
    on, last = data[1], max(LOOKS)
    right = 1.14 * laplace(last, 1)
    if up is None:
        up = 1.6 * at_radius(on, last, re_squared(on) ** .5 * UNIT ** .5) ** 2 / UNIT
    inside = on[:, 0] <= 1.02 * last
    ax.plot(laplace(on[inside, 0], 1), re_squared(on)[inside], "-", color=colour(1), lw=1.2, zorder=3)
    slope = at_radius(on, REF, re_squared(on)) / laplace(REF, 1)
    ax.plot([0, right], [0, slope * right], ":", color=style.GREY, lw=1.4, zorder=2)
    for mark in LOOKS:
        points = []
        for sigma, s in data.items():
            k = abs(np.log(s[:, 0] / mark)).argmin()
            x, y = laplace(s[k, 0], sigma), re_squared(s)[k]
            if abs(s[k, 0] / mark - 1) > .02 or cover > 1 and not reached(s, mark, cover) or x > right or y > up:
                continue
            points.append((x, y))
            symbol(ax, mark, sigma, x, y, lift=0 if sigma else .02)
        ax.plot(*zip(*sorted(points)), "-", color="0.72", lw=.7, zorder=1)
        for sigma, run in smaller.items():
            ring(ax, mark, sigma, laplace(mark, sigma), at_radius(run, mark, re_squared(run)))
    x = min(.768 * up / slope, .66 * right)
    along(ax, x, x * slope, "inertio-capillary\nbalance, slope $We_j$", slope * (H / up) / (W / right), True, style.GREY)
    end = data[0] if reached(data[0], last, cover) else on
    ax.text(.025 * right, at_radius(end, last, re_squared(end)) + .08 * up, "no surface\ntension", color=NO_TENSION, ha="left", va="bottom")
    ax.set(xlim=(0, right), ylim=(0, up), xlabel=r"$La_j=(\sigma/\sigma_0)\,r_j/Oh^2$", ylabel="$Re_j^2/10^3$")
    ax.xaxis.set_major_locator(MaxNLocator(4, steps=[1, 2, 5, 10]))
    ax.yaxis.set_major_locator(MaxNLocator(6, steps=[1, 2, 5, 10]))
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(PLAIN)
    style.style_axes(ax)
    ax.tick_params(axis="y", pad=CLEAR)


def slashes(ax, x, y, along_x):
    """Two short strokes across a spine, at both edges of a break; x, y in mm of ax."""
    for d in (0, BREAK):
        px, py = (x + d, y) if along_x else (x, y + d)
        ax.plot([px - .55, px + .55], [py - .75, py + .75] if along_x else [py - .4, py + .4], "-", color=style.INK, lw=style.LW_SPINE + .1, clip_on=False, zorder=20)


def ratios(fig, foot, data, smaller, cover):
    """Four axes: the logarithmic part, a strip for zero on the left, one below, and the cell where both are zero."""
    near = ZERO + BREAK
    main = style.axes_mm(fig, RIGHT + near, foot + near, W - near, H - near)
    left = style.axes_mm(fig, RIGHT, foot + near, ZERO, H - near)
    below = style.axes_mm(fig, RIGHT + near, foot, W - near, ZERO)
    cell = style.axes_mm(fig, RIGHT, foot, ZERO, ZERO)
    for ax, x, y, hidden in ((main, 1, 1, ("left", "bottom")), (left, 0, 1, ("right", "bottom")), (below, 1, 0, ("left", "top")), (cell, 0, 0, ("right", "top"))):
        for logarithmic, axis, scale, limits in ((x, ax.xaxis, ax.set_xscale, ax.set_xlim), (y, ax.yaxis, ax.set_yscale, ax.set_ylim)):
            if logarithmic:
                scale("log")
                limits(ENDS)
                axis.set_major_locator(LogLocator(numticks=9))
                axis.set_minor_locator(LogLocator(subs=range(2, 10), numticks=99))
                axis.set_minor_formatter(NullFormatter())
            else:
                limits(0, 1)
                axis.set_major_locator(FixedLocator([0]))
                axis.set_minor_locator(NullLocator())
            axis.set_major_formatter(PLAIN)
        style.style_axes(ax)
        ax.tick_params(which="both", **{side: side not in hidden for side in ("left", "right", "top", "bottom")}, labelleft=not x, labelbottom=not y)
        ax.tick_params(axis="y", pad=CLEAR)
        for side in hidden:
            ax.spines[side].set_visible(False)
        ax.patch.set_visible(False)
    main.plot([LOW, ENDS[1]], [LOW, ENDS[1]], ":", color=style.GREY, lw=1.4, zorder=2)
    cell.plot([0, 1], [0, 1], ":", color=style.GREY, lw=1.4, zorder=2)
    for ax, ends in ((main, ENDS), (left, (0, 1))):
        ax.plot(ends, [1, 1], "-", color=style.GREY, lw=.7, zorder=1)
    main.text(1.07 * LOW, 10 ** (.137 * np.log10(HIGH / LOW) / 2), r"independent of $\sigma$", color=style.GREY, ha="left", va="baseline")
    for sigma, s in data.items():
        for r in LOOKS:
            if reached(s, r, cover) and reached(data[1], r, cover):
                symbol(main if sigma else left, r, sigma, sigma, (at_radius(s, r) / at_radius(data[1], r)) ** 2, True)
    if smaller:
        for r in LOOKS:
            ring(left, r, 0, 0, (at_radius(smaller[0], r) / at_radius(smaller[1], r)) ** 2, True)
    x = LOW * (HIGH / LOW) ** .216
    along(main, x, x, "inertio-capillary balance", 1, False, style.GREY)
    page = style.Key(fig, RIGHT, foot, W, H).ax
    for edge in (0, H):
        slashes(page, ZERO, edge, True)
    for edge in (0, W):
        slashes(page, edge, ZERO, False)
    page.text(W / 2, -6.85, r"$\sigma/\sigma_0$", ha="center", va="baseline")
    page.text(-7.1, H / 2, r"$(v_j(\sigma)/v_j(\sigma_0))^2$", rotation=90, ha="right", va="center")
    return page


def key(fig, foot, cuts):
    """One row for the symbols, one for the cuts, one for the colours."""
    k = style.Key(fig, 0, 0, style.WIDTH * 25.4, foot - 10)
    y = 11.8 + foot - 23.5
    k.text(LEFT, y, "$r_j$:")
    for n, (r, (marker, size, _)) in enumerate(LOOKS.items()):
        at = LEFT + 8 + 17 * n
        k.ax.plot(at, y, ls="None", marker=marker, ms=size, mfc="white", mec=style.INK, mew=.7, clip_on=False)
        k.text(at + 2.6, y, f"${r:g}$")
    for x, words, full in zip((LEFT + 8, LEFT + 61), cuts, (True, False)):
        marker, size, _ = LOOKS[min(LOOKS)]
        k.ax.plot(x, 11.6, ls="None", marker=marker, ms=size + (0 if full else RING[0]), mfc=style.INK if full else "none", mec=style.INK, mew=0 if full else .9, clip_on=False)
        k.text(x + 2.9, 11.6, words)
    low, thick, zero, x = 4.8, 3., 7., 47.
    k.text(LEFT, low + thick / 2, r"$\sigma/\sigma_0$ from the cut on:")
    patch = style.axes_mm(fig, x, low, zero, thick)
    patch.set(facecolor=NO_TENSION, xlim=(-.5, .5), xticks=[0], yticks=[])
    patch.xaxis.set_major_formatter(PLAIN)
    bar = style.axes_mm(fig, x + zero + BREAK, low, RIGHT + W - x - zero - BREAK, thick)
    edges = np.geomspace(LOW, HIGH, 257)
    bar.pcolormesh(edges, [0, 1], np.sqrt(edges[1:] * edges[:-1])[None], cmap=MAP, norm=SCALE, rasterized=True)
    bar.set(xscale="log", xlim=(LOW, HIGH), yticks=[])
    bar.plot([1, 1], [0, 1], "-", color="white", lw=1.2)
    bar.xaxis.set_major_locator(FixedLocator([.1, .2, .5, 1, 2, 5, 10]))
    bar.xaxis.set_major_formatter(lambda v, _: r"$1\,(\sigma_0)$" if abs(v - 1) < 1e-6 else f"${v:g}$")
    bar.xaxis.set_minor_locator(NullLocator())
    for ax, side in ((patch, "right"), (bar, "left")):
        ax.tick_params(direction="out", width=style.LW_TICK, length=2, pad=1.5)
        ax.spines[side].set_visible(False)
    for edge in (low, low + thick):
        slashes(k.ax, x + zero, edge, True)


def draw(folder, jets, cover=1., upper=None, cuts=()):
    """folder: that of the figure, with data/interfaces.csv and data/runs.csv. jets: folder in shared/surface-tension.
    cover: a run counts at r_j once it has gone on to cover * r_j. upper: end of the vertical axis of (b). cuts: words of the key for the cut and the smaller cut."""
    run = lambda name: (lambda a: a[np.argsort(a[:, 0])])(sh.tension_run(jets, name))
    data = {float(r["sigma_over_sigma0"]): run(r["file"][6:-4]) for r in sh.rows(folder / "data/runs.csv")}
    smaller = {sigma: run(f"{sigma}-smaller-cut") for sigma in (0, 1)} if cuts else {}
    foot = 28.5 if cuts else 23.5
    fig = style.figure(foot + H + SPACE + TALL + 5)
    interfaces(fig, foot + H + SPACE, sh.rows(folder / "data/interfaces.csv"))
    b = style.axes_mm(fig, LEFT, foot, W, H)
    balance(b, data, smaller, cover, upper)
    c = ratios(fig, foot, data, smaller, cover)
    for ax, letter in ((b, "b"), (c, "c")):
        style.panel(ax, letter)
    key(fig, foot, cuts)
    style.save(fig, folder.name)
