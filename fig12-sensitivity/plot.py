"""Fig. 12: hybrid jets at Oh 0.030 for three meshes of the collapse and three neck cuts. (a) r_j against time from closure, (b) We_j against r_j.

Mesh (cells per smallest radius of curvature of the interface during the collapse): strength of the colour. Cut: r_m/16 plain line, r_m/5 circles, r_m/2 squares. Finest case: heaviest line.
A case without rows in data/we.csv and data/radius.csv is a placeholder, light grey and dashed. Add its rows to both files and it turns into data.
"""
import sys
from pathlib import Path

import numpy as np
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import placeholders as ph    # noqa: E402
import style    # noqa: E402
from shared import PLAIN, oh_colour, rows    # noqa: E402

MESH, CUT = (20, 15, 10), (16, 5, 2)
SHADE = {20: 1., 15: .62, 10: .38}
SHAPE = {16: None, 5: ("o", 3.5), 2: ("s", 3.1)}
FOOT, TALL, LEFT, WIDE, GAP = 36., 58., 11.5, 53.5, 14.5
FINEST = 2.6


def power(v, _=None):
    n = round(np.log10(v))
    return rf"$10^{{{n}}}$" if abs(np.log10(v) - n) < 1e-9 else rf"${v / 10 ** np.floor(np.log10(v)):.0f}\times10^{{{int(np.floor(np.log10(v)))}}}$"


def read(name, x, y):
    """{(cells, r_m over cut): rows}, in the order of the file."""
    out = {}
    for r in rows(HERE / "data" / name):
        out.setdefault((int(r["cells"]), int(r["r_m_over_cut"])), []).append((float(r[x]), float(r[y])))
    return {case: np.array(v) for case, v in out.items()}


DATA = read("we.csv", "r_j", "We_j")


def look(case):
    """Line and symbol of a case."""
    mesh, cut = case
    colour = style.shade(oh_colour(.030), SHADE[mesh]) if case in DATA else ph.GREY
    line = dict(color=colour, lw=FINEST if case == (20, 16) else 1., ls="-" if case in DATA else (0, (3, 1.6)), solid_capstyle="round")
    if SHAPE[cut] is None:
        return line, None
    return line, dict(ls="none", marker=SHAPE[cut][0], ms=SHAPE[cut][1], mfc="white", mec=colour, mew=.8)


def fill(data):
    """All nine curves. One that is not in the files is a placeholder: log-mean of the 10- and 20-cell curves, times the ratio of the cuts at 20 cells."""
    out = {(m, c): data[m, c] for m in MESH for c in CUT if (m, c) in data}
    if not ph.SHOW:
        return out
    ref = {c: np.log(out[20, c]) for c in CUT if (20, c) in out}
    ten = np.log(out[10, 16])
    for mesh in (15, 10):
        for cut in CUT:
            if (mesh, cut) in out:
                continue
            cuts = ref.get(cut, ref[16])
            x = np.linspace(max(cuts[0, 0], ten[0, 0], ref[16][0, 0]), min(cuts[-1, 0], ten[-1, 0], ref[16][-1, 0]), 120)
            y = np.interp(x, *ten.T) if mesh == 10 else (np.interp(x, *ten.T) + np.interp(x, *ref[16].T)) / 2
            out[mesh, cut] = np.exp(np.c_[x, y + np.interp(x, *cuts.T) - np.interp(x, *ref[16].T)])
    return out


def draw(ax, curves, marks):
    """marks: abscissae of the symbols; the two cuts and the three meshes take turns."""
    for case, c in curves.items():
        line, symbol = look(case)
        rank = MESH[::-1].index(case[0])
        ax.plot(*c.T, zorder=2 + rank + (.5 if case[1] == 16 else 0), **line)
        if symbol:
            at = marks[(CUT.index(case[1]) - 1 + 2 * (2 - rank))::6]
            at = at[(at >= c[0, 0]) & (at <= c[-1, 0])]
            ax.plot(at, np.exp(np.interp(np.log(at), *np.log(c).T)), zorder=6 + rank, **symbol)


def key(fig):
    k = style.Key(fig, LEFT, 0, 2 * WIDE + GAP, 25)
    x, y, step = {16: 28., 5: 60., 2: 86.}, {20: 15.2, 15: 9.4, 10: 3.6}, 5.8
    k.text(x[16] - 18, 21.4, r"$r_m/\ell_c\approx$")
    for cut in CUT:
        k.ax.text(x[cut] + 6, 21.4, f"${cut}$", ha="center", va="center")
    for mesh in MESH:
        k.ax.text(x[16] - 6.5, y[mesh], (r"$\kappa^{-1}/\Delta\approx$ " if mesh == 20 else "") + f"${mesh}$", ha="right", va="center")
        for cut in CUT:
            line, symbol = look((mesh, cut))
            k.ax.plot([x[cut], x[cut] + 12], [y[mesh]] * 2, **line)
            if symbol:
                k.ax.plot([x[cut] + 3.5, x[cut] + 8.5], [y[mesh]] * 2, **symbol)
    k.ax.add_patch(Rectangle((x[16] - 3, y[20] - 2.6), 28.5, 5.2, fill=False, ec=style.INK, lw=.9, zorder=5))
    for start, end in (((x[2] + 12, 18.7), (x[16], 18.7)), ((x[16] - 4.8, y[10] - 1.5), (x[16] - 4.8, y[20] + 1.2))):
        k.ax.annotate("", end, start, arrowprops=dict(arrowstyle="-|>", mutation_scale=6, lw=.7, color="0.45", shrinkA=0, shrinkB=0))
    k.ax.text(x[16] + 14, y[20], "finest", ha="left", va="center")
    if any((m, c) not in DATA for m in MESH for c in CUT):
        ph_text = "dashed grey:\nplaceholder"
        k.ax.text(x[2] + 15, (y[15] + y[10]) / 2, ph_text, ha="left", va="center", color="0.45", linespacing=1.1)


we, tau = fill(DATA), fill(read("radius.csv", "tau", "r_j"))
fig = style.figure(FOOT + TALL + 5)
a, b = (style.axes_mm(fig, LEFT + n * (WIDE + GAP), FOOT, WIDE, TALL) for n in (0, 1))
early = style.axes_mm(fig, LEFT + 28.5, FOOT + 7.5, 23.5, 21.)
inset = style.axes_mm(fig, LEFT + WIDE + GAP + 8.2, FOOT + 7.5, 28., 29.5)
draw(a, tau, np.geomspace(3e-6, .8, 66))
draw(early, tau, np.geomspace(2.7e-6, 2.3e-5, 30))
draw(b, we, np.geomspace(3.6e-4, .95, 66))
draw(inset, we, np.geomspace(3.6e-4, 2e-3, 36))
if ph.SHOW and any((m, c) not in DATA for m in MESH for c in CUT):
    ph.word(early, .62, .1, r"\scriptsize PLACEHOLDER")
    ph.word(inset, .55, .07, r"\scriptsize PLACEHOLDER")
a.set(xscale="log", yscale="log", xlim=(2e-6, 1), ylim=(2e-4, 1.5), xlabel=r"$\tau$", ylabel="$r_j$")
a.xaxis.set_major_locator(FixedLocator([1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1]))
a.yaxis.set_major_locator(FixedLocator([1e-3, 1e-2, 1e-1, 1]))
b.set(xscale="log", yscale="log", xlim=(2.3e-4, 1.4), ylim=(.2, 700), xlabel="$r_j$", ylabel="$We_j$")
b.yaxis.set_major_locator(FixedLocator([1, 10, 100]))
b.yaxis.set_major_formatter(PLAIN)
inset.set(xscale="log", xlim=(3e-4, 2.1e-3), ylim=(190, 288))
inset.xaxis.set_major_locator(FixedLocator([1e-3]))
inset.xaxis.set_major_formatter(FuncFormatter(power))
inset.yaxis.set_major_locator(FixedLocator([200, 220, 240, 260, 280]))
early.set(xscale="log", yscale="log", xlim=(2.4e-6, 2.4e-5), ylim=(2.9e-4, 1.8e-3))
early.xaxis.set_major_locator(FixedLocator([1e-5]))
early.yaxis.set_major_locator(FixedLocator([1e-3]))
for axis in (inset.xaxis, early.xaxis, early.yaxis):
    axis.set_minor_formatter(NullFormatter())
for ax in (a, b, inset, early):
    style.style_axes(ax)
style.panel(a, "a")
style.panel(b, "b")
key(fig)
style.save(fig, HERE.name)
