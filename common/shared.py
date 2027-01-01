"""What several figures share: reading the data, the colours and symbols of each Oh, the jets, the cones and a few marks."""
import csv
from pathlib import Path

import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

import style

SHARED = Path(__file__).resolve().parents[1] / "shared"
PLAIN = FuncFormatter(lambda v, _: f"${v:g}$")
NO_TENSION = "#D55E00"                               # colour of a jet without surface tension
WALL = 2.3                                           # width of an interface behind a cone line
SLOPE = r"$s=\mathrm{d}\ln We_j/\mathrm{d}\ln r_j$"
LAW = r"$We_j\propto r_j^{(3\alpha-2)/\alpha}=r_j^{-0.30}$"
RANGES = "0.009_0.05", "0.009_0.025", "0.02_0.05"     # of r, for the cone; the first is the one behind every prediction


# ---- data

def rows(path):
    """Rows of a CSV as dictionaries of text; lines with # are comments."""
    with open(path, newline="") as handle:
        return list(csv.DictReader(line for line in handle if line[0] != "#"))


def columns(table, *names):
    """Columns of rows() as an array of numbers."""
    return np.array([[float(r[n]) for n in names] for r in table])


OH_TABLE = [(float(r["Oh"]), r["hex"]) for r in rows(SHARED / "oh-colours.csv")]


def oh_colour(oh):
    """One Oh, one colour, in every figure."""
    return min(OH_TABLE, key=lambda row: abs(row[0] - oh))[1]


SHAPE = {.025: ("s", 3.3), .030: ("o", 3.6), .035: ("^", 3.8), .040: ("D", 3.0)}      # symbol and size of Basilisk C at each Oh


def cones():
    """{Oh: cone near the axis of the 20-cell collapse from which the hybrid jet leaves (walls/closure.csv)}; a value still to come is nan."""
    out = {}
    for r in rows(SHARED / "walls/closure.csv"):
        v = {k: float(x or "nan") for k, x in r.items()}
        out[v["Oh"]] = {**v, "beta_closure": v["beta_" + RANGES[0]], "beta_1e-4": v["beta_1e-4_" + RANGES[0]]}
    return out


def segments(name):
    """Interface in walls/ as (n, 2, 2) of (z, r)."""
    return columns(rows(SHARED / f"walls/{name}.csv"), "z1", "r1", "z2", "r2").reshape(-1, 2, 2)


def cone_at_closure(oh):
    """Semiangle at closure in radians."""
    return np.radians(cones()[oh]["beta_closure"])


def interface_near_axis(oh):
    """Segments (z, r) of the interface in the first frame with a jet, z from the apex of the cone at closure."""
    return segments(f"wall-near-{oh:.3f}-first-jet") - (cones()[oh]["apex_closure"], 0)


def hybrid_jet(oh):
    """r_j, We_j of the hybrid jet with 20 cells at Oh 0.025, 0.030, 0.035 or 0.040, in order of r_j."""
    a = columns(rows(SHARED / f"hybrid-jets/oh{oh:.3f}.csv"), "r_j", "We_j")
    return a[np.argsort(a[:, 0])]


def maxima():
    """{Oh: [(cut, max We_j, r_m)]}, the main cut first."""
    out = {}
    for r in rows(SHARED / "hybrid-jets/maxima.csv"):
        out.setdefault(float(r["Oh"]), []).append(tuple(float(r[k]) for k in ("cut", "max_We_j", "r_m")))
    return {oh: sorted(m, key=lambda x: abs(x[0] - (6e-5 if oh < .05 else 1.5e-4))) for oh, m in sorted(out.items())}


def basilisk_jets():
    """{run: r_j, We_j} of the three Basilisk C jets at Oh 0.030."""
    out = {}
    for r in rows(SHARED / "basilisk-jets-oh0.030.csv"):
        out.setdefault(r["run"], []).append((float(r["r_j"]), float(r["We_j"])))
    return {k: np.array(v) for k, v in out.items()}


def tension_run(folder, name):
    """r_j, v_j, tau of a jet whose surface tension changed at the cut. Rows marked 0 in a column `valid` lie too close to the cut and are left out."""
    table = rows(SHARED / "surface-tension" / folder / f"sigma-{name}.csv")
    return columns([r for r in table if r.get("valid", "1") == "1"], "r_j", "v_j", "tau")


# ---- numbers

def at_radius(run, r, values=None):
    """v_j (or values) of a run at r, straight in ln-ln between its rows."""
    return np.exp(np.interp(np.log(r), np.log(run[:, 0]), np.log(run[:, 1] if values is None else values)))


def intervals(r, w, top=.025, ratio=2):
    """Every interval of rows with r_j <= top that spans at least the given ratio: first and last r_j, and alpha = 2/(3 - s), s the slope of ln We_j over ln r_j."""
    r, w = r[r <= top], w[r <= top]
    return np.array([(r[i], r[j], 2 / (3 - np.polyfit(np.log(r[i:j + 1]), np.log(w[i:j + 1]), 1)[0]))
                     for i in range(len(r)) for j in range(i + 1, len(r)) if r[j] >= ratio * r[i]])


def local_slope(a, dense=60):
    """Slope of ln We_j over ln r_j in a sliding window of a factor of two; the rows are interpolated to `dense` points per decade."""
    x, y = np.log(a[:, 0]), np.log(a[:, 1])
    g = np.arange(x[0], x[-1], np.log(10) / dense)
    v = np.interp(g, x, y)
    half = int(round(np.log(2) / 2 / (g[1] - g[0])))
    t = np.arange(-half, half + 1) * (g[1] - g[0])
    return np.exp(g[half:len(g) - half]), np.convolve(v, t[::-1], "valid") / (t @ t)


# ---- marks

def pale(oh):
    """Colour of an interface behind a cone line."""
    return style.shade(oh_colour(oh), .42)


def ticks(axis, values, form="{:g}"):
    axis.set_major_locator(FixedLocator(values))
    axis.set_major_formatter(FuncFormatter(lambda v, _: "$" + form.format(v) + "$"))
    axis.set_minor_formatter(NullFormatter())


def bar(ax, x, y, lo, hi, colour, gap=0):
    """Thin capped bar; it stops at the symbol, gap from its centre."""
    for a, b in ((lo, y - gap), (y + gap, hi)):
        ax.plot([x, x], sorted((a, b)), "-", color=colour, lw=.7, solid_capstyle="butt", zorder=4)
    ax.plot([x, x], [lo, hi], ls="none", marker="_", ms=4.2, mew=.7, mec=colour, zorder=4)


def hybrid_mark(ax, x, y, lo, hi, colour):
    """Filled diamond: exponent fitted to a hybrid jet."""
    bar(ax, x, y, lo, hi, colour)
    ax.plot(x, y, "D", ms=4.7, mfc=style.shade(colour, .55), mec=colour, mew=.6, zorder=5)


def basilisk_mark(ax, x, y, lo, hi, colour, gap):
    """Open circle: exponent fitted to Basilisk C jets."""
    bar(ax, x, y, lo, hi, colour, gap)
    ax.plot(x, y, "o", ms=5., mfc="none", mec=colour, mew=1.1, zorder=7)


def along(ax, x, y, text, slope, above, colour, gap=4):
    """Text along a line of the given slope on the page, gap points from it."""
    angle, off = np.arctan(slope), gap if above else -gap
    ax.annotate(text, (x, y), xytext=(-off * np.sin(angle), off * np.cos(angle)), textcoords="offset points", color=colour, ha="center",
                va="bottom" if above else "top", rotation=np.degrees(angle), rotation_mode="anchor")
