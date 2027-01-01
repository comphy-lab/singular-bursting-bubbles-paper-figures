"""tau for the rows of sensitivity-030.csv. t0: zero of the straight line through r_n(t) for 1.5e-4 <= r_n <= 5e-4, where the neck moves at a constant speed; same rule for both collapses.
Writes rj-tau-030.csv: the old columns, then tau (since closure t0) and tau_cut (since the cut at l_c)."""
import csv, os, numpy as np
from closure import neck, I
R = I + "HYBRID_RUNS/runs/"
def line(n, lo=1.5e-4, hi=5e-4):
    q = neck(R + n + "/collapse.txt"); k = (q[:, 1] >= lo) & (q[:, 1] <= hi); t1 = q[k, 0].mean(); p = np.polyfit(q[k, 0] - t1, q[k, 1], 1); return t1 - p[1] / p[0], -p[0], np.abs(np.polyval(p, q[k, 0] - t1) / q[k, 1] - 1).max(), q
def jet(n):
    a = [l.rstrip("\n").split("\t") for l in open(R + n + "/collapse.txt")]; h = [x.lstrip("# ") for x in a[0]]; i = [h.index(k) for k in ("time", "r_j")]; q = np.array([[float(v[j]) for j in i] for v in a[1:] if len(v) == len(h)]); return q[np.isfinite(q).all(1)]
import json
K = {("20", "6e-05"): ("JO030k20R-cut6e-5",), ("20", "0.000183"): ("J030k20R-cut0.000183", "J030k20R-cut0.000183-f1", "J030k20R-cut0.000183-f2", "J030k20R-cut0.000183-f3", "../../HYBRID_FIRST/machine2/runs/J030k20R-cut0.000183-on", "../machine3/second/runs/J030k20R-cut0.000183-on2"), ("20", "0.000492"): ("J030k20R-cut0.000492",), ("10", "6e-05"): ("JO030k10R-cut6e-5",)}
if __name__ == "__main__":
    T0 = {}
    for c, n in (("20", "N030k20R-machine3"), ("10", "N030k10R-set")):
        T0[c], u, miss, q = line(n); v = [line(n, *w)[0] - T0[c] for w in ((1.2e-4, 5e-4), (1.5e-4, 3e-4), (2e-4, 5e-4), (3e-4, 6.2e-4))]; print("%s cells: t0 %.10f, speed %.1f, largest miss %.1f %%; other windows move t0 by" % (c, T0[c], u, 100 * miss), " ".join("%+.1e" % x for x in v), "| neck still 6.0e-5 wide at t0 %+.2e" % (q[-1, 0] - T0[c]))
    rows = list(csv.DictReader(open("sensitivity-030.csv"))); out, S = [], {}
    f4 = {}
    for f in ("fig4-20cells-030.csv", "fig4-20cells-030-to-rj1.csv"):
        for x in csv.DictReader(open(os.path.expanduser("WORK_A/F/curves/") + f)): f4["%.8e" % float(x["r_j"])] = float(x["tau"])
    for key, runs in K.items():
        tc = json.load(open(R + runs[0] + "/transfer.json"))["t"]; J = np.concatenate([jet(n) for n in runs if os.path.exists(R + n + "/collapse.txt")]); mine = [r for r in rows if (r["cells_per_radius_of_curvature"], r["l_c"]) == key]; miss = 0; worst = 0
        for r in mine:
            x = float(r["r_j"]); d = abs(J[:, 1] / x - 1); i = d.argmin()
            if d[i] < (6e-7 if key[1] == "0.000492" else 2e-8): t = J[i, 0]          # the 4.92e-4 rows are stored with 7 digits
            elif key[1] == "0.000183" and r["r_j"] in f4: t = tc + f4[r["r_j"]]; miss += 1
            else: raise SystemExit("no row for %s %s, nearest %.1e" % (key, r["r_j"], d[i]))
            if key[1] == "0.000183" and r["r_j"] in f4: worst = max(worst, abs(t - tc - f4[r["r_j"]]))
            out.append({**r, "tau": "%.8e" % (t - T0[key[0]]), "tau_cut": "%.8e" % (t - tc)}); S.setdefault(key, []).append((x, t - T0[key[0]], t - tc))
        a = np.array(S[key]); print(key, len(mine), "rows, %d of them timed by the stored tau of Fig. 4 only; cut at tau %+.3e; time rises with r_j: %s; stored tau against table %.1e" % (miss, tc - T0[key[0]], bool((np.diff(a[:, 1]) > 0).all()), worst))
    with open("rj-tau-030.csv", "w") as g: w = csv.DictWriter(g, out[0], lineterminator="\n"); w.writeheader(); w.writerows(out)
    at = lambda k, x, c: np.exp(np.interp(np.log(x), np.log(np.array(S[k])[:, 0]), np.log(np.array(S[k])[:, c]))) if np.array(S[k])[0, 0] <= x <= np.array(S[k])[-1, 0] else np.nan
    ref = ("20", "0.000183")
    for c, name in ((1, "since closure"), (2, "since the cut")):
        print("time at which the base passes r_j,", name)
        for x in (3.5e-4, 5e-4, 7e-4, 1e-3, 1.4e-3, 1e-2):
            print("   r_j %.1e:" % x, " | ".join("%s cells, l_c %s %.3e (%+.1f %%)" % (*k, at(k, x, c), 100 * (at(k, x, c) / at(ref, x, c) - 1)) for k in K if np.isfinite(at(k, x, c))))
    print("r_j at the same tau")
    for c, name in ((1, "since closure"), (2, "since the cut")):
        for tau in (3e-6, 5e-6, 7e-6, 1e-5, 1.3e-5):
            v = {k: (np.exp(np.interp(np.log(tau), np.log(np.maximum(np.array(S[k])[:, c], 1e-12)), np.log(np.array(S[k])[:, 0]))) if np.array(S[k])[0, c] <= tau <= np.array(S[k])[-1, c] else np.nan) for k in K}; print("  ", name, "%.1e:" % tau, " ".join("%s/%s %.4e (%+.1f %%)" % (*k, v[k], 100 * (v[k] / v[ref] - 1)) for k in K if np.isfinite(v[k])))
