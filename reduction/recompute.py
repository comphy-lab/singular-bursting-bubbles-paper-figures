"""Makes the stored rows of the finite-element jets once more from the output of the runs, and prints how far they are from the stored ones.

Usage: python recompute.py RUNS [-v]

RUNS/NAME/collapse.txt is the output of the run NAME of records.csv and of runs/commands.csv in the hybrid repository. A jet that was carried on lies in NAME.1, NAME.2, ... or NAME/1, NAME/2, ...
For every row of every stored curve: the row of the output with the nearest r_j. Printed: the largest relative difference in r_j, We_j and tau.
-v prints every curve. Exit code 1 if a run is missing or a difference is above 2e-3.
"""
import csv
import re
import sys
from pathlib import Path

import numpy as np

from jet_rows import folders, jet
from tension_set import JETS

ROOT = Path(__file__).resolve().parents[1]
RUNS, VERBOSE = Path(sys.argv[1]), "-v" in sys.argv
LIMIT = 2e-3
found, missing = [], []


def rows(path):
    with open(ROOT / path, newline="") as handle:
        return list(csv.DictReader(line for line in handle if line[0] != "#"))


def output(name):
    """Rows of one jet, all its parts; None if there is no output."""
    parts = folders(RUNS, name)
    if not parts:
        missing.append(name)
        return None
    return np.vstack([jet(p / "collapse.txt", every=True) for p in parts])


def compare(where, name, stored):
    """stored: r_j, We_j, tau (nan where the file has none)."""
    a = output(name)
    if a is None:
        return
    a = np.column_stack([a[:, 0], a[:, 1] ** 2 * a[:, 0], a[:, 2]])
    off = np.empty((len(stored), 3))
    for k, (r, we, tau) in enumerate(stored):
        near = a[abs(a[:, 0] / r - 1).argmin()]
        off[k] = abs(near / (r, we, tau) - 1)
    found.append((where, name, len(stored), *(np.nanmax(c) if np.isfinite(c).any() else np.nan for c in off.T)))


def cut_name(text):
    return f"{float(text):g}"


def jets(path, r="r_j", we="We_j", oh=None, cells=None):
    """A file with one row per r_j and columns Oh, cells, cut that name the jet."""
    groups = {}
    for x in rows(path):
        key = f"jet-{float(x.get('Oh') or oh):g}-{x.get('cells') or cells}-{cut_name(x['cut'])}"
        groups.setdefault(key, []).append((float(x[r]), float(x[we]), float(x.get("tau") or "nan")))
    for key, stored in groups.items():
        if key == "jet-0.05-10-0.0003" and len(stored) == 2:            # the second row is the jet of the second collapse
            compare(path, key + "-second", stored[1:])
            stored = stored[:1]
        compare(path, key, stored)


jets("shared/hybrid-jets/by-cut.csv")
jets("shared/hybrid-jets/maxima.csv", "r_m", "max_We_j")
jets("fig06-regularization/data/half-rm-cuts.csv", "r_m", "max_We_j", cells=20)
jets("figB1-sensitivity/data/we.csv", oh=.03)
for path in sorted((ROOT / "shared/hybrid-jets").glob("oh*.csv")):
    name = str(path.relative_to(ROOT))
    if "every-row" in name:
        jets(name)
    else:
        oh, cells, cut = re.search(r"Oh ([\d.]+), (\d+) cells, neck cut at ([\d.e-]+\d)", path.read_text()).groups()
        compare(name, f"jet-{float(oh):g}-{cells}-{cut_name(cut)}", [(float(x["r_j"]), float(x["We_j"]), float(x["tau"])) for x in rows(name)])
for gas in ("with-gas", "without-gas"):
    for path in sorted((ROOT / "shared/surface-tension" / gas).glob("*.csv")):
        sigma = path.stem.removeprefix("sigma-")
        name = f"nogas-sigma{sigma}" if gas == "without-gas" else JETS[sigma][2]
        compare(str(path.relative_to(ROOT)), name, [(float(x["r_j"]), float(x["v_j"]) ** 2 * float(x["r_j"]), float(x["tau"])) for x in rows(path)])

bad = [f for f in found if max(np.nan_to_num(f[3:])) > LIMIT]
for where, name, n, r, we, tau in found if VERBOSE else bad:
    print(f"{where}: {name}: {n} rows, r_j {r:.1e}, We_j {we:.1e}, tau {tau:.1e}")
numbers = np.array([f[3:] for f in found])
print(f"{len(found)} curves, {sum(f[2] for f in found)} rows; largest relative difference: r_j {np.nanmax(numbers[:, 0]):.1e}, We_j {np.nanmax(numbers[:, 1]):.1e}, tau {np.nanmax(numbers[:, 2]):.1e}")
print(f"{len(bad)} curves above {LIMIT:g}; runs without output here: {', '.join(missing) or 'none'}")
sys.exit(1 if bad or missing else 0)
