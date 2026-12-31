"""Fig. 6: (a) Re_j at the maximum of We_j and (b) the radius r_m of that maximum, against Oh; insets, We_j of the hybrid jets.

(a) Dash-dotted line and band: mean and one standard deviation of Re_m over the jets with Oh 0.020 to 0.0425. (b) Dashed: mean of r_m from 0.020 to 0.025.
Solid: ell_mu = (Re_m Oh/K)^(alpha/(2 alpha - 1)), alpha = 0.607, K fitted in ln r_m to the jets with 0.027 to 0.0425; band: Re_m one standard deviation up and down.
Symbols: main cut filled white, larger cuts by their ratio to r_m; diamonds, Basilisk C alone.
"""
import sys
from pathlib import Path

import matplotlib.patheffects as effects
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import ListedColormap, Normalize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import shared as sh    # noqa: E402
import style    # noqa: E402
from shared import oh_colour, ticks    # noqa: E402

ALPHA = .607
E = ALPHA / (2 * ALPHA - 1)
W, H, LEFT, FOOT = 54., 61., 11.5, 24.
RIGHT = style.WIDTH * 25.4 - W - 2.4
MARK = {0: dict(marker="o", ms=3.2, mew=1.), 1: dict(marker="o", ms=6., mew=.7), 2: dict(marker="s", ms=7.8, mew=.65)}      # cut below 0.1 r_m, about r_m/5, about r_m/2
MAX = sh.maxima()
HALF, BASILISK = (sh.columns(sh.rows(HERE / "data" / f"{n}.csv"), "Oh", "max_We_j", "r_m") for n in ("half-rm-cuts", "basilisk-maxima"))
reynolds = lambda oh, we, r: np.sqrt(we * r) / oh
CONICAL = np.array([(oh, reynolds(oh, *m[0][1:]), m[0][2]) for oh, m in MAX.items() if oh < .0445])
REM, SD = CONICAL[:, 1].mean(), CONICAL[:, 1].std(ddof=1)
RISE = CONICAL[CONICAL[:, 0] > .0265]
K = np.exp(np.mean(np.log(REM * RISE[:, 0] / RISE[:, 2] ** (1 / E))))
PLATEAU = CONICAL[CONICAL[:, 0] < .0255][:, 2].mean()


def length(oh, rem=REM):
    return (rem * np.asarray(oh) / K) ** E


def curves():
    """{Oh: r_j, We_j}: the main cut, then the other cuts beyond its last row, then the outer rows. Where the jet base jumps between two rows the line is open."""
    inner, outer = {}, {}
    for r in sh.rows(sh.SHARED / "hybrid-jets/by-cut.csv"):
        oh, point = float(r["Oh"]), (float(r["r_j"]), float(r["We_j"]))
        if r["part"] == "inner":
            inner.setdefault(oh, {}).setdefault(float(r["cut"]), []).append(point)
        else:
            outer.setdefault(oh, []).append(point)
    for oh in (.025, .030, .035, .040):
        outer.setdefault(oh, []).extend(map(tuple, sh.hybrid_jet(oh)))
    out = {}
    for oh, cuts in inner.items():
        main = min(cuts, key=lambda c: abs(c - (6e-5 if oh < .05 else 1.5e-4)))
        t = sorted(cuts[main])
        for more in (*(cuts[c] for c in cuts if c != main), outer.get(oh, [])):
            last = t[-1][0]
            for p in sorted(more):
                if p[0] > last * 1.002:
                    t.append(p)
        for i in [i for i in range(1, len(t)) if t[i][0] > 1.5 * t[i - 1][0] and t[i][0] > .01][::-1]:
            t.insert(i, (np.nan, np.nan))
        out[oh] = np.array(t)
    return out


def points(ax, value):
    for oh, runs in MAX.items():
        for n, (cut, we, r) in enumerate(runs):
            kind = 0 if cut / r <= .1 else 1 if cut / r < .3 else 2
            if n and kind == 0:
                continue
            thread = oh > .0445                           # drawn over the filled diamond of Basilisk C
            ax.plot(oh, value(oh, we, r), ls="None", mfc="white" if thread else "none", mec=oh_colour(oh), zorder=6 - kind, **MARK[kind],
                    path_effects=[effects.withStroke(linewidth=1.5, foreground="white")] if thread and kind == 0 else None)
    for oh, we, r in HALF:
        ax.plot(oh, value(oh, we, r), ls="None", mfc="none", mec=oh_colour(oh), zorder=3, **MARK[2])
    for oh, we, r in BASILISK:
        ax.plot(oh, value(oh, we, r), "D", ms=5.8, mfc=oh_colour(oh), mec="white", mew=.35, zorder=4)


dash = (0, (7, 2.2, 1.4, 2.2))
fig = style.figure(FOOT + H + 5)
a, b = (style.axes_mm(fig, x, FOOT, W, H) for x in (LEFT, RIGHT))
c = style.axes_mm(fig, LEFT + 14.5, FOOT + 9., 37, 25.5)
d = style.axes_mm(fig, RIGHT + 13, FOOT + 32.5, 30, 25.5)
a.axhspan(REM - SD, REM + SD, color=".88", lw=0, zorder=0)
a.axhline(REM, color=style.INK, lw=style.LW_THEORY, ls=dash, zorder=1)
a.text(.0189, 18.2, rf"$Re_m={REM:.1f}\pm{SD:.1f}$", ha="left", va="center")
points(a, reynolds)
a.set(xlim=(.018, .0525), ylim=(0, 23), xlabel="$Oh$", ylabel="$Re_j(r_m)$")
ticks(a.yaxis, [0, 5, 10, 15, 20])
x = np.geomspace(.0182, .0535, 80)
b.fill_between(x, length(x, REM - SD), length(x, REM + SD), color=".88", lw=0, zorder=0)
b.plot(x, length(x), "-", color=style.INK, lw=style.LW_THEORY, zorder=1)
b.plot(x[[0, -1]], [PLATEAU] * 2, ls=(0, (5, 2.5)), color=style.INK, lw=style.LW_THEORY, zorder=1)
b.text(.0191, 1.42e-3, r"$r_m\propto Oh^0$", ha="left", va="center")
b.text(.0522, 5.2e-4, rf"$r_m=\ell_\mu\propto Oh^{{{E:.2f}}}$", ha="right", va="center")
points(b, lambda oh, we, r: r)
b.set(xscale="log", yscale="log", xlim=(.0182, .0535), ylim=(1.8e-4, 2.2e-1), xlabel="$Oh$", ylabel="$r_m$")
b.yaxis.labelpad = 1
for ax in (a, b):
    ticks(ax.xaxis, [.02, .03, .04, .05], "{:.2f}")
for oh, t in curves().items():
    _, we, r = MAX[oh][0]
    c.plot(np.sqrt(t[:, 0] * t[:, 1]) / oh, t[:, 1], "-", color=oh_colour(oh), lw=.9)
    c.plot(reynolds(oh, we, r), we, "o", ms=2.3, mfc="white", mec=oh_colour(oh), mew=.7, zorder=5)
    d.plot(t[:, 0] / length(oh), t[:, 1] / we, "-", color=oh_colour(oh), lw=.9)
c.axvspan(REM - SD, REM + SD, color=".88", lw=0, zorder=0)
c.axvline(REM, color=style.INK, lw=.7, ls=dash, zorder=0)
d.axvspan((1 - SD / REM) ** E, (1 + SD / REM) ** E, color=".88", lw=0, zorder=0)
d.axvline(1, color=style.INK, lw=.7, zorder=0)
c.set(xscale="log", yscale="log", xlim=(6, 125), ylim=(.6, 500), xlabel="$Re_j$", ylabel="$We_j$")
d.set(xscale="log", yscale="log", xlim=(.12, 4000), ylim=(2e-3, 2), xlabel=r"$r_j/\ell_\mu$", ylabel=r"$We_j/\max(We_j)$")
ticks(c.xaxis, [10, 20, 40, 80]), ticks(c.yaxis, [1, 10, 100]), ticks(d.xaxis, [1, 10, 100, 1000]), ticks(d.yaxis, [.01, .1, 1])
for ax in (c, d):
    ax.xaxis.labelpad = ax.yaxis.labelpad = 0
for ax in (a, b, c, d):
    style.style_axes(ax)
bar = fig.colorbar(ScalarMappable(Normalize(.0195, .0505), ListedColormap([h for _, h in sh.OH_TABLE])), cax=style.axes_mm(fig, 6.5, 8.2, 25, 2.2), orientation="horizontal", ticks=[.02, .03, .04, .05])
bar.ax.set_xticklabels(["$0.02$", "$0.03$", "$0.04$", "$0.05$"])
bar.outline.set_linewidth(style.LW_SPINE)
bar.ax.minorticks_off()
bar.ax.tick_params(width=style.LW_TICK, length=style.TICK_LENGTH, pad=style.TICK_PAD)
k = style.Key(fig, 0, 0, style.WIDTH * 25.4, 13.5)
k.text(1, 9.3, "$Oh$")
x, y, row = 39, 10.2, style.ROW
k.marker(x + 2, y, "", marker="D", ms=5.8, mfc=style.INK, mec="white", mew=.35)
k.text(x + 8, y, r"{\scshape Basilisk C}")
k.ax.fill_between([x, x + 6.5], y - row - 1.2, y - row + 1.2, color=".88", lw=0)
k.text(x + 8, y - row, "$\\pm1$ standard deviation in $Re_m$")
for n, label in enumerate((r"hybrid, $\ell_c\approx6\times10^{-5}\ (\lesssim r_m/10)$", r"hybrid, $\ell_c\approx r_m/5$", r"hybrid, $\ell_c\approx r_m/2$")):
    k.marker(x + 47, y - n * row, "", mfc="none", mec=style.INK, **MARK[n])
    k.text(x + 50.5, y - n * row, label)
style.panel(a, "a")
style.panel(b, "b")
style.save(fig, HERE.name)
