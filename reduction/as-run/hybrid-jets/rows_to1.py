"""Rows of one jet carried on to r_j 1 (Fig. 12): python rows_to1.py NAME CELLS CUT STORED.csv T0RUN OUT. Stored rows, then the stages of fig12-to-rj1, same columns and t0 rule as rows_new.py. Compares with the 20-cell curves."""
import csv, glob, json, os, sys, numpy as np
src = open("rows_new.py").read().split("old = list(")[0]; exec(src.split('"""', 2)[2]); F = B + "JETS_TO_1_B1/"
name, cells, L, stored, t0run, out = sys.argv[1:7]
t0 = line(t0run)[0]; s = list(csv.DictReader(open(stored))); tc = json.load(open(sorted(glob.glob(F + "runs/%s-s*/summary.json" % name))[-1]))["t_cut"]
assert all((x["cells_per_radius_of_curvature"], x["l_c"]) == (cells, L) for x in s)
print("tau_cut - tau: stored %.6e, mine %.6e" % (float(s[0]["tau_cut"]) - float(s[0]["tau"]), t0 - tc))
parts = [F + "parents/" + name] + sorted(glob.glob(F + "runs/%s-s*" % name)); q = up(np.concatenate([x for x in (jet(p) for p in parts) if len(x)])); rl = float(s[-1]["r_j"])
ov = q[(q[:, 1] >= float(s[0]["r_j"])) & (q[:, 1] <= rl)]; sr = np.array([[float(x["r_j"]), float(x["We_j"])] for x in s]).T
if len(ov): print("overlap with the stored rows: %d rows, We_j within %.2e" % (len(ov), np.abs(ov[:, 1] * ov[:, 2] ** 2 / np.exp(np.interp(np.log(ov[:, 1]), np.log(sr[0]), np.log(sr[1]))) - 1).max()))
n = q[q[:, 1] > rl * (1 + 1e-6)]
R = s + [{"Oh": "0.030", "cells_per_radius_of_curvature": cells, "l_c": L, "r_m_over_l_c": s[0]["r_m_over_l_c"], "r_j": "%.8e" % r, "We_j": "%.6f" % (r * v * v), "v_j": "%.6f" % v, "Re_j": "%.5f" % (v * r / .03), "tau": "%.8e" % (t - t0), "tau_cut": "%.8e" % (t - tc)} for t, r, v in n]
a = np.array([[float(x[k]) for k in ("r_j", "We_j", "tau")] for x in R]); print(len(s), "stored to %.4e +" % rl, len(n), "new, r_j to %.4e, r_j rises %s, tau rises %s, largest step in ln r_j %.3f" % (a[-1, 0], (np.diff(a[:, 0]) > 0).all(), (np.diff(a[:, 2]) > 0).all(), np.diff(np.log(a[:, 0])).max()))
for f, c in (("rj-tau-030-", list(R[0])), ("sensitivity-030-", list(R[0])[:8])):
    with open(f + out + ".csv", "w") as g: w = csv.DictWriter(g, c, lineterminator="\n", extrasaction="ignore"); w.writeheader(); w.writerows(R)
old = list(csv.DictReader(open("./rj-tau-030.csv"))); G = lambda R, k: np.array([[float(x["r_j"]), float(x[k])] for x in R]).T
T = {"20 cells r_m/5": [x for x in old if (x["cells_per_radius_of_curvature"], x["l_c"]) == ("20", "0.000183")], "20 cells r_m/2": list(csv.DictReader(open("rj-tau-030-20cells-half-rm-to-1.00e+0.csv")))}
if os.path.exists("rj-tau-030-10cells-half-rm-to-1.00e+0.csv") and not out.startswith("10cells-half"): T["10 cells r_m/2"] = list(csv.DictReader(open("rj-tau-030-10cells-half-rm-to-1.00e+0.csv")))
at = lambda s, x: np.exp(np.interp(np.log(x), np.log(s[0]), np.log(s[1]), left=np.nan, right=np.nan)); X = np.array([5e-4, 9.65e-4, 2e-3, 5e-3, 1e-2, 1.5e-2, 2e-2, 3e-2, 5e-2, .1, .2, .3, .5, .7, 1.])
print("%-26s" % "over, %      r_j", " ".join("%7.1e" % x for x in X))
for k in T:
    for z in ("We_j", "tau"): print("%-26s" % (z + " " + k), " ".join("%+7.2f" % v for v in 100 * (at(G(R, z), X) / at(G(T[k], z), X) - 1)))
