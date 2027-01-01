"""Rows r_j, v_j, tau of a jet from the finite-element code: shared/surface-tension/*/sigma-*.csv and, with We_j = v_j^2 r_j, shared/hybrid-jets.

Usage: python jet_rows.py RUN/collapse.txt [CONTINUED_RUN/collapse.txt ...] > jet.csv
       python jet_rows.py --at 0.02 RUN/collapse.txt      v_j at one r_j, from a straight line through ln Q_j over ln r_j within 10 %
collapse.txt has one row per time step, with named columns. A row is kept if every later row has a larger r_j. A continued run replaces the first one from its first r_j on.
"""
import sys

import numpy as np


def jet(path, every=False):
    """r_j, v_j, tau of the rows after the cut; every: also those with a larger r_j than a later row."""
    with open(path) as handle:
        names = handle.readline().lstrip("# ").rstrip("\n").split("\t")
        r, q, tau = (names.index(k) for k in ("r_j", "Q_j", "tau"))
        rows = [line.rstrip("\n").split("\t") for line in handle]
    a = np.array([[float(x[k]) for k in (r, q, tau)] for x in rows if len(x) == len(names) and x[r].strip() != "nan"]).reshape(-1, 3)
    a = a[np.isfinite(a).all(1) & (a[:, 1] > 0) & (a[:, 2] > 0)]
    if not len(a):
        return a
    later = np.minimum.accumulate(a[::-1, 0])[::-1]
    if not every:
        a = a[np.r_[a[:-1, 0] < later[1:], True]]
    return np.column_stack([a[:, 0], a[:, 1] / (np.pi * a[:, 0] ** 2), a[:, 2]])


def folders(runs, name):
    """Output folders of one run, in order: RUNS/NAME, or the parts of a run that was carried on, NAME.1, NAME.2, ... or NAME/1, NAME/2, ... Empty if there are none."""
    if (runs / name / "collapse.txt").exists():
        return [runs / name]
    for part in (lambda k: runs / f"{name}.{k}", lambda k: runs / name / str(k)):
        found = []
        while (part(len(found) + 1) / "collapse.txt").exists():
            found.append(part(len(found) + 1))
        if found:
            return found
    return []


def joined(paths):
    out = jet(paths[0])
    for path in paths[1:]:
        more = jet(path)
        out = np.vstack([out[out[:, 0] < more[0, 0]], more])
    return out


def at(a, r, width=.1):
    """v_j at r_j = r."""
    x = np.log(a[:, 0] / r)
    near = abs(x) <= width
    return np.exp(np.polyfit(x[near], np.log(a[near, 1] * a[near, 0] ** 2), 1)[1]) / r ** 2


if __name__ == "__main__":
    if sys.argv[1] == "--at":
        print(f"{at(joined(sys.argv[3:]), float(sys.argv[2])):.5g}")
    else:
        print("r_j,v_j,tau")
        for row in joined(sys.argv[1:]):
            print("{:.7g},{:.8g},{:.9g}".format(*row))
