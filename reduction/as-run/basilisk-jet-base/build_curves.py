"""Fill data/curves (r_j, We_j, Q_j, Re_j, valid) and data/radius (time, r_j, base height z_b) from saved results.

Usage: build_curves.py HYBRID_ROOT. Reads only; no value is rescaled, smoothed or thinned.
Q_j = r_j^2 u_j WITHOUT pi; We_j = r_j u_j^2; Re_j = sqrt(We_j r_j)/Oh.
Basilisk: jet base rebuilt from saved snapshots (seven-column quadratic minimum of the VOF
heights); valid = accepted fit, inner foot, at least 20 cells per r_j.
"""
import csv
import sys
from pathlib import Path

import numpy as np

DROPPED = []
ROOT, DATA = Path(sys.argv[1]), Path(__file__).resolve().parents[1] / "data"


def write(name, first, r, u, oh, valid, t, z):
    valid = np.asarray(valid, bool)
    order = np.argsort(t)
    r, u, valid, t, z = (np.asarray(v)[order] for v in (r, u, valid, t, z))
    span = f"{r[valid].min():.5g} to {r[valid].max():.5g}" if valid.any() else "none"
    with open(DATA / "curves" / f"{name}.csv", "w") as out:
        out.write(f"# Oh={oh:g}; {first[0]}; status={first[1]}; valid r_j={span}\n# {first[2]}\n# {first[3]}\n")
        out.write("r_j,We_j,Q_j,Re_j,valid\n")
        for a, b, v in zip(r, u, valid):
            out.write(f"{a:.7g},{a * b * b:.6g},{a * a * b:.6g},{a * b / oh:.5g},{int(v)}\n")
    with open(DATA / "radius" / f"{name}.csv", "w") as out:
        out.write("t,r_j,z_b,valid\n")
        out.writelines(f"{c:.12g},{a:.7g},{b:.8g},{int(v)}\n" for c, a, b, v in zip(t, r, z, valid))
    print(f"{name:28s} rows {len(r):5d} valid {valid.sum():5d}  {span}")


def basilisk():
    runs = {}
    for source in ("H/snapshots-full.csv", "J/jet-rebuilt.csv", "R/snapshots.csv"):
        for row in csv.DictReader(open(ROOT / source)):
            run = row.get("case") or row["run"]
            if row["r_rec"] in ("", "nan"):        # no accepted base in this snapshot: listed, not plotted
                DROPPED.append((source.split("/")[1], run, row["t"], row.get("qc", ""), row.get("branch_qc", "")))
                continue
            r, q, we = (float(row[k]) for k in ("r_rec", "Q_rec", "We_rec"))
            assert abs(q * q / np.pi ** 2 / r ** 3 / we - 1) < 1e-6, (run, "flux definition")
            good = row.get("qc", "ok") == "ok" and row.get("branch_qc", "ok") == "ok"
            runs.setdefault(run, []).append((float(row["t"]), r, q / np.pi / r ** 2,
                                             good and float(row["cells_rec"]) >= 20, int(row["level"]),
                                             float(row.get("Oh") or .03), float(row["z_rec"])))
    for run in "oh0.020-a oh0.020-b oh0.020-c oh0.020-d oh0.025-b oh0.025-a oh0.025-c oh0.027-a oh0.028-a oh0.030-c oh0.030-d oh0.030-b oh0.035-a oh0.040-c oh0.040-b oh0.045-a".split():
        t, r, u, ok, level, oh, z = map(np.array, zip(*sorted(runs[run])))
        write(f"basilisk_{run}", (f"solver=Basilisk two-phase, run {run}, level {level.min()} to {level.max()} at the base",
              "saved snapshots", "r_j: innermost surface minimum rebuilt from snapshots; u_j: disc mean axial velocity",
              "valid: accepted fit on the inner foot, at least 20 cells per r_j"), r, u, oh[0], ok, t, z)


basilisk()
for name, head, rows in (("dropped-snapshots.csv", "source,run,t,qc,branch_qc", DROPPED),):
    (DATA / name).write_text("\n".join([head, *(",".join(map(str, r)) for r in rows)]) + "\n")
