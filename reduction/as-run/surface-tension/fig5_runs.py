"""The runs of Fig. 5, named in one file, data/fig5-runs.json, or in the file of data/ whose name (*.json) is among the arguments. To replace them, change that file only.

stem         name of the figure and its tables; m5-final if absent
status       words printed in the figure; "" for none
since        words after sigma/sigma_0 in the key: from when on the runs differ
marks        the r_j at which the runs are compared, at most five, rising
sigma_shown  smallest and largest sigma/sigma_0 on the axis of (c) and in the colours; runs outside go into the table only (sigma = 0 is always shown)
first_valid  smallest r_j used from a run folder
interfaces   the frames of row (a), a file in data/ (columns in m5_final.py); "" leaves the row empty. exact: true if they were taken at the very r_j of the marks
cover        a run counts at a mark once it has gone on to cover times that r_j; 1 if absent
waiting      words in a panel of row (a) without both frames; "no frame" if absent.
upper_b      upper end of the axis of Re_j^2/1000 in (b); 1.6 times the value of the sigma_0 run at its largest mark if absent
provisional  what to do with runs that carry "provisional": true: "out", not drawn, in the table only (also if absent); "open", open symbols; "full", like the others
runs         sigma (over sigma_0) and source. Runs with 1 and 0 must be there. A source is either
             a CSV in data/ with the columns r_j, v_j, rdot_j, tau, z_b, valid (any order; more columns do no harm; # lines are skipped), or
             a run folder that holds collapse.txt, or a list of folders if the run was continued, below the folder given to m5_final.py; its surface tension is checked against the log.
             All runs in units of sigma_0, also for sigma = 0. v_j is the mean speed of the liquid through the disc of radius r_j, Q_j/(pi r_j^2).
smaller_cut  optional: off and on, two CSV files like a source, without surface tension and with sigma_0, both cut at a smaller neck; marks, the r_j at which the point sigma = 0 is taken from them
             (off over on in (c), never over the runs above); drawn open and not joined to the others
Runs may end at different r_j: a run appears at the marks that it and the run with sigma_0 have both reached.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

from common import DATA
from speeds import slope

COLUMNS = "tau", "r_j", "v_j", "rdot_j", "z_b"
T, R, U, RDOT, Z = range(5)
CONFIG = json.loads((DATA / next((a for a in sys.argv[1:] if a.endswith(".json")), "fig5-runs.json")).read_text())


def from_csv(path):
    with open(path, newline="") as handle:
        rows = [r for r in csv.DictReader(line for line in handle if line[0] != "#") if float(r["valid"]) == 1]
    return np.array([[float(r[c]) for c in COLUMNS] for r in rows])


def from_folders(folders, first, sigma):
    """The solver's own rows: r_j below that of every later row; dr_j/dt from a parabola in tau over +-0.1 in ln r_j (speeds.py)."""
    parts = []
    for folder in folders:
        with open(folder / "collapse.txt") as handle:
            head = handle.readline().lstrip("# ").rstrip("\n").split("\t")
            rows = [line.rstrip("\n").split("\t") for line in handle]
        a = np.array([[float(row[head.index(n)]) for n in ("tau", "r_j", "z_b", "Q_j", "surface_energy", "area")] for row in rows if len(row) == len(head)])
        assert np.allclose(a[:, 4], sigma * a[:, 5], rtol=1e-3, atol=1e-9), (folder.name, "surface tension in the log", np.median(a[:, 4] / a[:, 5]), "expected", sigma)
        parts.append(a if not parts else a[a[:, 0] > parts[-1][-1, 0]])
    a = np.vstack(parts)
    a = a[np.isfinite(a[:, :4]).all(1) & (a[:, 3] > 0)]
    a = a[a[:, 1] < np.append(np.minimum.accumulate(a[::-1, 1])[::-1][1:], np.inf)]
    t, r, z, q = a[a[:, 1] >= first, :4].T
    rdot = np.array([slope(t, r, r, i, .1)[0] for i in range(len(r))])
    out = np.column_stack([t, r, q / np.pi / r ** 2, rdot, z])
    return out[np.isfinite(out).all(1)]


def smaller_cut():
    """The two runs with a smaller cut (without surface tension, with sigma_0) and their marks; None if the file names none."""
    c = CONFIG.get("smaller_cut")
    return c and (*(s[np.argsort(s[:, R])] for s in (from_csv(DATA / c[k]) for k in ("off", "on"))), c["marks"])


def load(root=None):
    """{sigma/sigma_0: rows with the columns COLUMNS}, in order of sigma."""
    out = {}
    for run in CONFIG["runs"]:
        sigma, source = float(run["sigma"]), run["source"]
        if isinstance(source, str) and source.endswith(".csv"):
            s = from_csv(DATA / source)
        else:
            assert root, "the folder that holds the runs is needed: m5_final.py RUN_ROOT"
            s = from_folders([Path(root) / f for f in ([source] if isinstance(source, str) else source)], CONFIG["first_valid"], sigma)
        s = s[np.argsort(s[:, R])]
        assert len(s) > 1 and (np.diff(s[:, R]) > 0).all() and (s[:, [T, R, U]] > 0).all() and sigma not in out, run
        out[sigma] = s
    assert 1 in out and 0 in out, "the runs with sigma_0 and without surface tension are needed"
    return dict(sorted(out.items()))
