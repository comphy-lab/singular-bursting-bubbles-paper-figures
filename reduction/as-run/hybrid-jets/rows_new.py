"""Rows of two finished jets at Oh .030, cut r_m/2, in the columns of rj-tau-030.csv: 20 cells to r_j 1 (stored rows to 1.40e-3, then the continued jet) and 15 cells to r_j .01.
t0 as in tau.py (line through r_n(t), 1.5e-4 to 5e-4). Check: the 20-cell curve against the stored one with cut r_m/5."""
import csv, glob, json, os, sys, numpy as np
sys.path.insert(0, "."); os.environ.setdefault("X", "1")
from closure import neck, I
B = "RUNS/"; RM = 9.653e-4; L = "0.000492"
def jet(p):
    a = [l.rstrip("\n").split("\t") for l in open(p + "/collapse.txt") if l.strip()]; h = [x.lstrip("# ") for x in a[0]]; i = [h.index(k) for k in ("time", "r_j", "V_j")]
    q = np.array([[float(v[j]) for j in i] for v in a[1:] if len(v) == len(h)]); return q[np.isfinite(q).all(1) & (q[:, 1] > 0)]
def up(q): return q[np.r_[True, q[1:, 1] > np.maximum.accumulate(q[:, 1])[:-1]]]
def line(f, lo=1.5e-4, hi=5e-4):
    q = neck(f); k = (q[:, 1] >= lo) & (q[:, 1] <= hi); m = q[k, 0].mean(); p = np.polyfit(q[k, 0] - m, q[k, 1], 1); return m - p[1] / p[0], k.sum(), np.abs(np.polyval(p, q[k, 0] - m) / q[k, 1] - 1).max()
old = list(csv.DictReader(open("./rj-tau-030.csv"))); F = B + "JETS_TO_1_B1/"
t20 = line(I + "HYBRID_RUNS/runs/N030k20R-machine3/collapse.txt"); t15 = line(B + "JETS_MORE/jets15/out/N030K15/neck/collapse.txt"); print("t0 20 cells %.10f (%d rows, miss %.2g) | 15 cells %.10f (%d rows, miss %.2g)" % (*t20, *t15))
def row(c, t, r, v, t0, tc): return {"Oh": "0.030", "cells_per_radius_of_curvature": c, "l_c": L, "r_m_over_l_c": "%.1f" % (RM / float(L)), "r_j": "%.8e" % r, "We_j": "%.6f" % (r * v * v), "v_j": "%.6f" % v, "Re_j": "%.5f" % (v * r / .03), "tau": "%.8e" % (t - t0), "tau_cut": "%.8e" % (t - tc)}
# 20 cells
s = [x for x in old if (x["cells_per_radius_of_curvature"], x["l_c"]) == ("20", L)]; tc = json.load(open(I + "HYBRID_RUNS/runs/J030k20R-cut0.000492/transfer.json"))["t"]
print("time of the cut: stored %.12f, new %.12f; stored tau_cut - tau %.6e, mine %.6e" % (tc, json.load(open(F + "runs/20c2-s03/summary.json"))["t_cut"], float(s[0]["tau_cut"]) - float(s[0]["tau"]), t20[0] - tc))
q = up(np.concatenate([jet(F + "parents/20c2")] + [jet(x) for x in sorted(glob.glob(F + "runs/20c2-s*"))])); n0 = len(q); rl = float(s[-1]["r_j"]); q = q[q[:, 1] > rl * (1 + 1e-6)]
print("20 cells: stored rows %d to %.5e, We_j there %s; new %d of %d, first r_j %.5e We_j %.4f" % (len(s), rl, s[-1]["We_j"], len(q), n0, q[0, 1], q[0, 1] * q[0, 2] ** 2))
R20 = s + [row("20", *z, t20[0], tc) for z in q]
# 15 cells
p = B + "JETS_MORE/jets15/out/N030K15/0.000492"; tc = json.load(open(p + "/summary.json"))["t_cut"]; q = up(jet(p)); q = q[q[:, 1] >= float(L)]; R15 = [row("15", *z, t15[0], tc) for z in q]
for name, R in (("20cells-half-rm-to-1.00e+0", R20), ("15cells-half-rm-to-1.00e-2", R15)):
    a = np.array([[float(x[k]) for k in ("r_j", "We_j", "tau", "tau_cut")] for x in R]); print(name, len(R), "rows, r_j %.4e to %.4e, r_j rises: %s, tau rises: %s" % (a[0, 0], a[-1, 0], (np.diff(a[:, 0]) > 0).all(), (np.diff(a[:, 2]) > 0).all()), "largest We_j %.2f at %.3e" % (a[:, 1].max(), a[a[:, 1].argmax(), 0]))
    for f, c in (("rj-tau-030-", list(R[0])), ("sensitivity-030-", list(R[0])[:8])):
        with open(f + name + ".csv", "w") as g: w = csv.DictWriter(g, c, lineterminator="\n", extrasaction="ignore"); w.writeheader(); w.writerows(R)
G = lambda R, k: np.array([[float(x["r_j"]), float(x[k])] for x in R]).T; T = [x for x in old if (x["cells_per_radius_of_curvature"], x["l_c"]) == ("20", "0.000183")]
at = lambda s, x: np.exp(np.interp(np.log(x), np.log(s[0]), np.log(s[1]), left=np.nan, right=np.nan)); X = np.array([5e-4, 7.4e-4, 9.65e-4, 1.4e-3, 2e-3, 5e-3, 1e-2, 2e-2, 5e-2, .1, .2, .3, .5, .7, 1.]); print("%-34s" % "r_j", " ".join("%7.1e" % x for x in X))
for a, R in (("20 cells r_m/2", R20), ("15 cells r_m/2", R15)):
    for k in ("We_j", "tau"): print("%-34s" % f"{k}, {a} over 20 r_m/5, %", " ".join("%+7.2f" % z for z in 100 * (at(G(R, k), X) / at(G(T, k), X) - 1)))
