"""Own cone of one 20-cell collapse made by tools/lane.py: python own.py OH CASE_FOLDER MAIN_JET [OTHER_JET ...]. Reading as in this folder (walls.py, rows.py): tau = 0 = last open frame, neck radius 6e-5; wall from the neck height in that frame, .15 up; minimax cone fit.
Writes out/cone-time-OH.csv, out/closure-OH.csv, out/wall-near-OH.csv (columns as in own-cone/)."""
import glob, os, sys, numpy as np
sys.path.insert(0, "."); import walls as w; from pathlib import Path
from scipy.optimize import brentq; from scipy.special import eval_legendre, hyp2f1
oh, D, main, *other = sys.argv[1:]; K = ("0.009_0.05", "0.009_0.025", "0.02_0.05"); O = (1, 0, 2); os.makedirs("out", exist_ok=True)
def state(f):
    with np.load(f) as z: return float(z["t"]), z["main"][:, 0], z["main"][:, 1]
def neck(r, z):
    i = [k for k in range(1, len(r) - 1) if r[k] <= r[k - 1] and r[k] < r[k + 1]]; k = min(i, key=lambda k: r[k]); return r[k], z[k]
t6, r6, z6 = state(D + "/neck/neck-r0.000060.npz"); rn, foot = neck(r6, z6)
def frames(run): return [x for x in (w.one((oh, f, t6, foot)) for f in sorted(glob.glob(D + "/" + run + "/profiles/profile_*.txt"))) if x]
cav = [x for x in frames("neck") if x["stage"] == "cavity" and x["tau"] < -1e-9]; jet = [x for x in frames(main) if x["stage"] == "jet" and x["tau"] > 0 and x["r_j"] is not None]
F = cav + [dict(tau=0., stage="cavity", r=r6, z=z6, r_j=None, fixed=w.fit(r6, z6, foot), closure=1)] + jet; F.sort(key=lambda x: x["tau"]); T = np.array([x["tau"] for x in F]); B = np.array([[x["fixed"][k][0] for k in O] for x in F])
c = next(x for x in F if "closure" in x)["fixed"]; at = [np.interp(1e-4, T, B[:, k]) if T[-1] >= 1e-4 else np.nan for k in range(3)]; j = jet[0] if jet else None
P = lambda nu, b: hyp2f1(-nu, nu + 1, 1, (1 + np.cos(np.radians(b))) / 2)          # P_nu(-cos b)
def alpha(b): x = np.linspace(.05, .95, 400); y = np.array([P(q, b) for q in x]); i = np.where(y[:-1] * y[1:] < 0)[0][0]; return 1 / (2 - brentq(P, x[i], x[i + 1], args=(b,)))
print("Oh", oh, "closure t %.9f neck %.1e at z %.6f; frames: %d cavity from %.2e, %d jet to %.2e" % (t6, rn, foot, len(cav) + 1, T[0], len(jet), T[-1]))
print("at closure:", " | ".join("%s: %.2f deg, miss %.4f, alpha %.4f" % (K[q], c[k][0], c[k][2], alpha(c[k][0])) for q, k in enumerate(O)), "| apex %.6f" % c[1][1]); print("at tau 1e-4:", np.round(at, 2), "alpha", ["%.4f" % alpha(a) if a == a else "-" for a in at])
if j: print("first jet frame tau %.2e r_j %.3e: %.2f deg, apex %.6f" % (j["tau"], j["r_j"], j["fixed"][1][0], j["fixed"][1][1]))
for o in other:
    q = [x for x in frames(o) if x["stage"] == "jet" and x["tau"] > 0 and x["tau"] < T[-1]]
    if q: d = np.array([[x["fixed"][k][0] - np.interp(x["tau"], T, B[:, n]) for n, k in enumerate(O)] for x in q]); print("other cut", o, len(q), "frames: differs at most", np.round(np.nanmax(abs(d), 0), 2))
with open("out/cone-time-%s.csv" % oh, "w") as g:
    g.write("Oh,run,tau," + ",".join("beta_%s,miss_%s" % (k, k) for k in K) + ",stage\n")
    for x in F:
        if -1.7e-4 < x["tau"] < 2.6e-4: g.write(",".join([oh, oh, "%.2e" % x["tau"]] + [v for k in O for v in ("%.2f" % x["fixed"][k][0], "%.4f" % x["fixed"][k][2])] + [x["stage"]]) + "\n")
f = lambda v, s: s % v if v is not None and v == v else ""
with open("out/closure-%s.csv" % oh, "w") as g:
    g.write("Oh,t_closure,neck_radius_there,neck_height," + ",".join("beta_%s" % k for k in K) + "," + ",".join("beta_1e-4_%s" % k for k in K) + ",apex_closure,tau_first_jet,r_j_first_jet,beta_first_jet,apex_first_jet\n")
    g.write(",".join([oh, "%.9f" % t6, "%.1e" % rn, "%.6f" % foot] + ["%.2f" % c[k][0] for k in O] + [f(a, "%.2f") for a in at] + ["%.6f" % c[1][1]] + ([f(j["tau"], "%.2e"), f(j["r_j"], "%.3e"), f(j["fixed"][1][0], "%.2f"), f(j["fixed"][1][1], "%.6f")] if j else [""] * 4)) + "\n")
def seg(path, r, z, keep):
    with open(path, "w") as g:
        g.write("z1,r1,z2,r2\n")
        for a in range(len(r) - 1):
            if keep(r[a], z[a]) or keep(r[a + 1], z[a + 1]): g.write("%.9g,%.9g,%.9g,%.9g\n" % (z[a], r[a], z[a + 1], r[a + 1]))
seg("out/wall-near-%s.csv" % oh, r6, z6, lambda a, b: a < .07 and c[1][1] - .04 < b < c[1][1] + .1)
