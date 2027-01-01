"""Rows and surfaces of the jets with gas whose surface tension was changed at the cut: Figs. 5 and D3.

Usage: python tension_set.py RUNS OUT                                       the whole set
       python tension_set.py --jet SIGMA_OVER_SIGMA0 CUT FOLDER [FOLDER ...]  rows of one jet, on the screen; every row

RUNS/NAME is the output of the jet NAME of runs/commands.csv in the hybrid repository; JETS below lists the names. A jet that was carried on lies in
NAME.1, NAME.2, ... or in NAME/1, NAME/2, ... as tools/rerun.py leaves it. Nothing is written there. A jet without output is named and left out.
OUT/sigma-*.csv are the files of shared/surface-tension/with-gas, OUT/interfaces.csv is that of fig05-no-surface-tension/data.

A row of collapse.txt is kept if every later one has a larger r_j. v_j = Q_j/(pi r_j^2). rdot_j is the slope of a parabola through r_j over tau, within 10 % of r_j.
valid = 1 from r_j = 7.5e-4 on; the figures use those rows only. Of the jets that are no line in a figure only the first and the last valid row and the two round each r_j of Fig. 5 are kept.
If the main jet without surface tension ends less than 1.16 times beyond an r_j of Fig. 5, one row is added at this r_j: ln v_j, ln tau and z_b straight over ln r_j.
Two neighbours that agree in 7 digits are written with 10, so that r_j rises in the file as it does in the jet.
Three jets are read up to the r_j in END only, where our rows for Fig. 5 end: the two that keep their surface tension go further for Figs. 4, 6 and B1, and that without was still running when its rows were read.
"""
import sys
from pathlib import Path

import numpy as np

from jet_rows import folders
from surface_at import HEAD, cropped, stored

FIRST, COVER, MARKS = 7.5e-4, 1.16, (.001, .005, .01, .02, .03)
MAIN, SMALL = "4.92e-4", "1.83e-4"
LARGE, FINE = "jet-0.03-20-0.000492", "jet-0.03-20-0.000183"
JETS = {        # file: surface tension over that before the cut, cut, run, every row or the reduced set
    "0": (0, MAIN, LARGE + "-sigma0", True), "0.125": (.125, MAIN, LARGE + "-sigma0.125", False), "0.1768": (.1767767, MAIN, LARGE + "-sigma0.1768", False),
    "0.25": (.25, MAIN, LARGE + "-sigma0.25", False), "0.3536": (.3535534, MAIN, LARGE + "-sigma0.3536", False), "0.5": (.5, MAIN, LARGE + "-sigma0.5", True),
    "0.7071": (.7071068, MAIN, LARGE + "-sigma0.7071", False), "1": (1, MAIN, LARGE, True), "1.414": (1.4142136, MAIN, LARGE + "-sigma1.414", True),
    "2": (2, MAIN, LARGE + "-sigma2", True), "2.828": (2.8284271, MAIN, LARGE + "-sigma2.828", True), "4": (4, MAIN, LARGE + "-sigma4", True),
    "5.657": (5.6568542, MAIN, LARGE + "-sigma5.657", True), "8": (8, MAIN, LARGE + "-sigma8", True),
    "0-smaller-cut": (0, SMALL, FINE + "-sigma0", False), "1-smaller-cut": (1, SMALL, FINE, False)}
END = {"0": .0300474, "1": .034885, "1-smaller-cut": .1008238}
T, R, V, RDOT, Z = range(5)


def slope(t, r, i, half=.1):
    """dr_j/dt at row i; nan at the two ends, where all rows lie on one side."""
    k = np.flatnonzero(abs(np.log(r / r[i])) <= half)
    if len(k) < 5:
        k = np.arange(max(0, i - 2), min(len(r), i + 3))
    if k[0] == i or k[-1] == i or len(k) < 5:
        return np.nan
    s = np.ptp(t[k])
    x = (t[k] - t[i]) / s
    return np.linalg.lstsq(np.column_stack([np.ones_like(x), x, x * x]), r[k], rcond=None)[0][1] / s


def output(folder):
    """tau, r_j, z_b, Q_j, surface energy, area of every step."""
    with open(folder / "collapse.txt") as handle:
        names = handle.readline().lstrip("# ").rstrip("\n").split("\t")
        lines = [line.rstrip("\n").split("\t") for line in handle]
    use = [names.index(n) for n in ("tau", "r_j", "z_b", "Q_j", "surface_energy", "area")]
    return np.array([[float(x[k]) for k in use] for x in lines if len(x) == len(names)])


def rows(sigma, parts, until=np.inf):
    """tau, r_j, v_j, rdot_j, z_b of a jet; each part goes on from the last time of the one before."""
    a = np.empty((0, 6))
    for folder in parts:
        new = output(folder)
        if not np.allclose(new[:, 4], sigma * new[:, 5], rtol=1e-3, atol=1e-9):
            sys.exit(f"{folder}: its surface tension is not {sigma:g} times that before the cut")
        a = np.vstack([a, new[new[:, 0] > a[-1, 0]] if len(a) else new])
    a = a[np.isfinite(a[:, :4]).all(1) & (a[:, 3] > 0) & ~(a[:, 1] > until)]
    a = a[a[:, 1] < np.append(np.minimum.accumulate(a[::-1, 1])[::-1][1:], np.inf)]
    t, r, z, q = a[:, :4].T
    out = np.column_stack([t, r, q / np.pi / r ** 2, [slope(t, r, i) for i in range(len(r))], z])
    good = np.isfinite(out[:, RDOT])
    good[-1] = True                              # the last row stays, without rdot_j
    return out[good]


def with_marks(a):
    """One more row at a mark that the jet passed, but not by COVER."""
    for m in MARKS:
        if a[0, R] < m < a[-1, R] < COVER * m:
            between = lambda y: np.interp(np.log(m), np.log(a[:, R]), y)
            row = [np.exp(between(np.log(a[:, T]))), m, np.exp(between(np.log(a[:, V]))), np.nan, between(a[:, Z])]
            a = np.insert(a, np.searchsorted(a[:, R], m), row, 0)
    return a


def reduced(r):
    """Numbers of the first and the last valid row and of the two round each mark."""
    valid = np.flatnonzero(r >= FIRST)
    k = np.searchsorted(r, [m for m in MARKS if r[-1] > m])
    return sorted({valid[0], valid[-1], *k, *(k - 1)})


def table(sigma, cut, a, full):
    """The lines of one file."""
    tension = {0: "no surface tension from the cut on", 1: "the surface tension of the collapse is kept"}.get(sigma, f"surface tension {sigma:.5g} times that of the collapse from the cut on")
    rest = "valid: r_j>=7.5e-4" if full else "reduced to the first and last valid row and the two rows round each r_j of Fig. 5"
    keep = range(len(a)) if full else reduced(a[:, R])
    r = ["%.7g" % a[k, R] for k in keep]
    tie = {j for i in range(1, len(r)) if r[i] == r[i - 1] for j in (i - 1, i)}
    r = ["%.10g" % a[k, R] if i in tie else x for i, (k, x) in enumerate(zip(keep, r))]
    lines = ["%s,%.6g,%s,%.7g,%.7f,%d" % (x, a[k, V], "nan" if np.isnan(a[k, RDOT]) else "%.5g" % a[k, RDOT], a[k, T], a[k, Z], a[k, R] >= FIRST) for k, x in zip(keep, r)]
    return [f"# with gas, Oh=0.03, collapse with 20 cells per radius of curvature, neck cut at r_n={cut}; {tension}; units of the collapse; tau counts from the cut; {rest}",
            "r_j,v_j,rdot_j,tau,z_b,valid", *lines]


def surfaces(on, off, fine):
    """Interfaces of the jets with (on) and without (off) surface tension at each mark. If the first stored none within 0.2 % of it, the nearest within 2 %, and that of the second next to it.
    fine: the jet without surface tension at the smaller cut, for a mark that the other did not reach."""
    lines, words = [], "; at r_j=0.001 both are at 1.015e-3"
    for m in MARKS:
        with_it = stored(on, m) or stored(on, m, landed=False, miss=.02)
        if not with_it:
            sys.exit(f"interfaces: the jet with sigma_0 has none near r_j = {m:g}")
        at = with_it[1]["r_j"]
        exact = abs(at / m - 1) <= .002
        without = stored(off, m if exact else at, landed=exact)
        if not without:
            without = stored(fine, m) or sys.exit(f"interfaces: none without surface tension near r_j = {m:g}")
            words += f"; at r_j={m:g} sigma 0 from the jet with the neck cut at r_n={SMALL}"
        lines += [*cropped(*with_it, 1, m), *cropped(*without, 0, m)]
    return [f"# with gas, Oh=0.03, collapse with 20 cells per radius of curvature, neck cut at r_n={MAIN}; interfaces as stored, sigma_over_sigma0=1 and 0 from the cut on; tau counts from the cut" + words, HEAD, *lines]


def main():
    words = sys.argv[1:]
    if len(words) > 3 and words[0] == "--jet":
        sigma, cut, *parts = words[1:]
        print("\n".join(table(float(sigma), cut, rows(float(sigma), [Path(p) for p in parts]), True)))
        return
    if len(words) != 2:
        sys.exit(__doc__)
    runs, out = map(Path, words)
    out.mkdir(parents=True, exist_ok=True)
    found = {}
    for name, (sigma, cut, run, full) in JETS.items():
        found[name] = folders(runs, run)
        if not found[name]:
            print(f"sigma-{name}.csv: no output of {run}")
            continue
        a = rows(sigma, found[name], END.get(name, np.inf))
        lines = table(sigma, cut, with_marks(a) if name == "0" else a, full)
        (out / f"sigma-{name}.csv").write_text("\n".join(lines) + "\n")
        print(f"sigma-{name}.csv: {len(lines) - 2} rows, to r_j {a[-1, R]:.5g}")
    if found["1"] and found["0"]:
        lines = surfaces(found["1"], found["0"], found["0-smaller-cut"])
        (out / "interfaces.csv").write_text("\n".join(lines) + "\n")
        print(f"interfaces.csv: {len(lines) - 2} nodes")


if __name__ == "__main__":
    main()
