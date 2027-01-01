"""Walls of the 20-cell collapses: every stored free surface with -1.7e-4 < tau < 2.6e-4, cone fit of table 1. Stored data only.
tau = 0 at closure: zero of the straight line through r_n(t), 1.5e-4 <= r_n <= 5e-4. Usage: walls.py -> frames.pkl, prints the checks."""
import sys, json, glob, pickle, numpy as np
from pathlib import Path
from multiprocessing import Pool
FR = Path("PAPER_FIGURES"); sys.path.insert(0, str(FR / "common"))
import cone
I = "RUNS/"; H = I + "HYBRID_RUNS/"; O = I + "OWN_CONE/machine2/"; F = I + "JETS_TO_1/runs/"
W = ((.009, .025), (.009, .05), (.02, .05))
S = {"0.025": ["machine3/025k20/runs/N025k20-set", "runs/J025k20-cut0.000155", "runs/J025k20-cut0.000155-t1"],
     "0.027": ["machine3/027k20/runs/N027k20-set", "runs/JO027k20-cut6e-5", "runs/J027k20-cut0.000154-t*", F + "027-s*"],
     "0.030": ["runs/N030k20R-half", "runs/J030k20R-cut0.000183", I + "TENSION_20_CELLS/runs/sigma1-on"],
     "0.0325": ["runs/N0325k20-set", "runs/JO0325k20-cut6e-5", "runs/JO0325k20-cut6e-5-t*", F + "0325-s*"],
     "0.035": [O + "N035k20-set", O + "JO035k20-cut6e-5", "runs/JO035k20-cut6e-5-t*"],
     "0.0375": ["runs/N0375k20-set", "runs/JO0375k20-cut6e-5", "runs/JO0375k20-cut6e-5-t*"],
     "0.040": ["machine3/040k20/runs/N040k20-set", "runs/JO040k20-cut6e-5", "runs/JO040k20-cut6e-5-t*"],
     "0.0425": [O + "N0425k20-set", O + "JO0425k20-cut6e-5", "runs/J0425k20-cut0.001808", "runs/J0425k20-cut0.000712-t1"]}
NECK = {"0.025": "N025k20-machine3", "0.027": "N027k20-machine3", "0.030": "N030k20R-machine3", "0.0325": "N0325k20-set", "0.035": "N035k20-machine2", "0.0375": "N0375k20-set", "0.040": "N040k20-machine3", "0.0425": "N0425k20-machine2"}
def full(g): return g if g[0] == "/" else H + g
def closure(oh):
    a = [l.rstrip("\n").split("\t") for l in open(H + "runs/" + NECK[oh] + "/collapse.txt")]; h = [x.lstrip("# ") for x in a[0]]; i = [h.index(k) for k in ("time", "r_n")]
    q = np.array([[float(v[j]) for j in i] for v in a[1:] if len(v) == len(h)]); q = q[np.isfinite(q).all(1)]; k = (q[:, 1] >= 1.5e-4) & (q[:, 1] <= 5e-4)
    m = q[k, 0].mean(); p = np.polyfit(q[k, 0] - m, q[k, 1], 1); return m - p[1] / p[0], q[-1, 0], q[-1, 1], int(k.sum())
def fit(r, z, foot, top=.15):
    o = []
    for lo, hi in W:
        k = (r >= lo) & (r <= hi) & (z > foot) & (z < foot + top); o.append(cone.fit(r[k], z[k]) if k.sum() >= 8 else (np.nan,) * 3)
    return o
def neck_state(oh):
    with np.load(H + "runs/" + NECK[oh] + "/neck-r0.000060.npz") as z: p = z["main"]; t = float(z["t"])
    r, x = p[:, 0], p[:, 1]; zn = x[np.argmin(np.where((x > x.min()) & (r > 1e-7), r, 9))]; return t, r, x, zn
def one(a):
    oh, f, t0, foot0 = a; l = open(f).read().split("\n"); h = json.loads(l[0][2:]); tau = h["time"] - t0
    if not -1.7e-4 < tau < 2.6e-4: return None
    q = np.array([list(map(float, y.split()[:5])) for y in l[2:] if y]); c = q[:, 0]; m = c == max(np.unique(c), key=lambda v: q[c == v, 1].max()); r, z = q[m, 1], q[m, 2]
    foot = h["z_n"] if h["phase"] == "pre" else h["z_b"]; own = fit(r, z, foot) if foot is not None else None
    return dict(oh=oh, file=f, tau=tau, stage="cavity" if h["phase"] == "pre" else "jet", r_n=h["r_n"], r_j=h["r_j"], z_n=h["z_n"], z_b=h["z_b"], r=r, z=z, fixed=fit(r, z, foot0), own=own, chains=len(np.unique(c)))
if __name__ == "__main__":
    J, C = [], {}
    for oh in S:
        t0, te, re, n = closure(oh); t, r, z, zn = neck_state(oh); C[oh] = dict(t0=t0, t6=t, zn=zn, neck=(r, z), fit=fit(r, z, zn)); print(oh, "closure %.9f (%d points), last neck state r_n %.1e at tau %.2e, neck height %.5f"%(t0, n, re, t - t0, zn))
        J += [(oh, f, t0, zn) for g in S[oh] for d in sorted(glob.glob(full(g))) for f in sorted(glob.glob(d + "/profiles/profile_*.txt"))]
    with Pool(8) as p: R = [x for x in p.imap(one, J, chunksize=4) if x]
    pickle.dump((C, R), open("frames.pkl", "wb"))
    for oh in S:
        for s in ("cavity", "jet"):
            q = [x for x in R if x["oh"] == oh and x["stage"] == s and x["own"]]; d = np.array([[x["own"][k][0] - x["fixed"][k][0] for k in range(3)] for x in q]); e = np.array([x["tau"] for x in q])
            print(oh, s, len(q), "tau %.2e..%.2e"%(e.min(), e.max()), "own foot minus fixed foot, degrees, worst per range:", *("%+.2f at %.1e"%(d[np.nanargmax(abs(d[:, k])), k], e[np.nanargmax(abs(d[:, k]))]) for k in range(3)), "| no foot:", sum(1 for x in R if x["oh"] == oh and x["stage"] == s and not x["own"]))
