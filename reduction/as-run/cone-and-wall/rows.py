"""Reads frames.pkl (walls.py) and the stored neck states; writes out/. tau = 0 = last open frame (neck radius 6e-5), as in cone-band.csv. The wall starts at the height of the neck in that frame (rule of table 1)."""
import csv, glob, json, pickle, sys, numpy as np, walls as w, cone
sys.path.insert(0, str(w.FR / "reduction")); from pathlib import Path
C, R = pickle.load(open("frames.pkl", "rb")); K = ("0.009_0.05", "0.009_0.025", "0.02_0.05"); ORDER = (1, 0, 2)      # walls.W: .009-.025, .009-.05, .02-.05
FAMILY = {"0.030": ("J030k20R-cut0.000183", "sigma1-on"), "0.0425": ("JO0425k20-cut6e-5", "J0425k20-cut0.000712-t1")}
old = {(a["Oh"], a["time"], a["window_in_r"]): float(a["beta_deg"]) for a in csv.DictReader(l for l in open("band-rows.csv") if l[0] != "#") if a["wall"] == "own wall 20 cells"}
def state(f):
    with np.load(f) as z: p, t = z["main"], float(z["t"])
    return t, p[:, 0], p[:, 1]
def neck(r, z):
    i = [k for k in range(1, len(r) - 1) if r[k] <= r[k - 1] and r[k] < r[k + 1]]; k = min(i, key=lambda k: r[k]); return r[k], z[k]
def seg(path, r, z, keep):
    with open(path, "w") as g:
        g.write("z1,r1,z2,r2\n"); n = 0
        for a in range(len(r) - 1):
            if keep(r[a], z[a]) or keep(r[a + 1], z[a + 1]): g.write("%.9g,%.9g,%.9g,%.9g\n" % (z[a], r[a], z[a + 1], r[a + 1])); n += 1
    return n
time, clos = [], []
for oh in w.S:
    t6, r6, z6 = state(w.H + "runs/" + w.NECK[oh] + "/neck-r0.000060.npz"); rn, foot = neck(r6, z6); F = []
    own = [x for x in R if x["oh"] == oh]; shift = C[oh]["t0"] - t6
    for x in own:
        tau = x["tau"] + shift; run = x["file"].split("/")[-3]
        if x["stage"] == "cavity" and tau > -1e-9: continue                       # the last open frame itself is added below
        if x["stage"] == "jet" and (tau <= 0 or x["r_j"] is None): continue
        F.append(dict(tau=tau, stage=x["stage"], run=run, r=x["r"], z=x["z"], r_j=x["r_j"], z_b=x["z_b"]))
    if oh == "0.030":
        for f in glob.glob(w.H + "runs/N030k20R-machine3/neck-r*.npz"):
            t, r, z = state(f)
            if t < t6 - 1e-9: F.append(dict(tau=t - t6, stage="cavity", run="states", r=r, z=z, r_j=None, z_b=None))
    F.append(dict(tau=0., stage="cavity", run="closure", r=r6, z=z6, r_j=None, z_b=None))
    for x in F: x["fit"] = w.fit(x["r"], x["z"], foot)
    F.sort(key=lambda x: x["tau"]); drop = []
    if oh in FAMILY:                                                           # one cut at a time; the others only as a check
        a, b = FAMILY[oh]; end = max(x["tau"] for x in F if x["run"] == a); drop = [x for x in F if x["stage"] == "jet" and x["run"] != a and not (x["run"] == b and x["tau"] > end)]; F = [x for x in F if not any(x is y for y in drop)]
    F = [x for x in F if -1.7e-4 < x["tau"] < 2.6e-4]; dedupe = []
    for x in F:
        if dedupe and abs(x["tau"] - dedupe[-1]["tau"]) < 1e-9: continue           # last frame of one run = first frame of the next
        dedupe.append(x)
    F = dedupe; T = np.array([x["tau"] for x in F]); B = np.array([[x["fit"][k][0] for k in ORDER] for x in F])
    j = next(x for x in F if x["stage"] == "jet"); at = [np.interp(1e-4, T, B[:, k]) for k in range(3)]; c = F[[x["run"] for x in F].index("closure")]["fit"]
    for x in F: time.append([oh, oh, "%.2e" % x["tau"]] + [v for k in ORDER for v in ("%.2f" % x["fit"][k][0], "%.4f" % x["fit"][k][2])] + [x["stage"]])
    clos.append([oh, "%.9f" % t6, "%.1e" % rn, "%.6f" % foot] + ["%.2f" % c[k][0] for k in ORDER] + ["%.2f" % v for v in at] + ["%.6f" % c[1][1], "%.2e" % j["tau"], "%.3e" % j["r_j"], "%.2f" % j["fit"][1][0], "%.6f" % j["fit"][1][1]])
    dif = [(c[k][0] - old[oh, "closure", K[q].replace("_", "-")], at[q] - old[oh, "1e-4", K[q].replace("_", "-")]) for q, k in enumerate(ORDER)]
    print(oh, len(F), "frames: %d cavity from %.2e, %d jet to %.2e; largest step after closure %.1e; bracket of 1e-4: %.2e %.2e"%(sum(x["stage"] == "cavity" for x in F), T[0], sum(x["stage"] == "jet" for x in F), T[-1], np.diff(T[T >= 0]).max(), T[T < 1e-4][-1], T[T >= 1e-4][0]))
    print("    minus cone-band.csv, degrees (closure, 1e-4):", *("%+.2f %+.2f |"%d for d in dif), "neck", "%.5f"%foot, "miss at closure %.4f"%c[1][2], "steps between frames, largest change in beta %.2f"%np.nanmax(abs(np.diff(B, axis=0))))
    if drop: d = np.array([[x["tau"]] + [x["fit"][k][0] - np.interp(x["tau"], T, B[:, q]) for q, k in enumerate(ORDER)] for x in drop if T[0] < x["tau"] < T[-1]]); print("    other cuts of the same collapse, %d frames %.1e to %.1e: beta differs by at most"%(len(d), d[:, 0].min(), d[:, 0].max()), np.round(abs(d[:, 1:]).max(0), 2))
    if oh == "0.030":
        s = [x for x in F if x["run"] == "states"]; h = [x for x in F if x["run"] == "N030k20R-half"]; a, b = np.array([x["tau"] for x in h]), np.array([x["fit"][1][0] for x in h]); print("    the two computations of the collapse, 0.009-0.05:", ["%.1e %+.2f"%(x["tau"], x["fit"][1][0] - np.interp(x["tau"], a, b)) for x in s if a[0] < x["tau"] < a[-1]])
    if oh in ("0.025", "0.030", "0.035"):
        for tag, r, z, apex in (("", r6, z6, c[1][1]), ("-first-jet", j["r"], j["z"], j["fit"][1][1])): print("    wall-near-%s%s.csv"%(oh, tag), seg("out/wall-near-%s%s.csv"%(oh, tag), r, z, lambda a, b: a < .07 and apex - .04 < b < apex + .1), "segments")
    if oh == "0.030":
        print("    wall-whole", seg("out/wall-whole-0.030.csv", r6, z6, lambda a, b: a < 1.25)); m = np.argmax(r6 >= 1.25); r, z = r6[:m], z6[:m]; s = np.r_[0, np.cumsum(np.hypot(np.diff(r), np.diff(z)))]
        def outer(r, z): k = (z >= -1.3) & (z <= -.25) & (r >= .2) & (r <= 1.1); a, b = np.polyfit(z[k], r[k], 1); return a, b, -b / a, np.degrees(np.arctan(a)), int(k.sum())
        u = np.linspace(0, s[-1], 20001); e = outer(np.interp(u, s, r), np.interp(u, s, z)); print("    outer line, nodes: slope %.5f c %.5f apex %.5f angle %.3f points %d"%outer(r, z), "| equal steps along the wall: slope %.5f c %.5f apex %.5f angle %.3f points %d"%e)
        ENDS = outer(r, z), e
with open("out/cone-time.csv", "w") as g: g.write("Oh,run,tau," + ",".join("beta_%s,miss_%s"%(k, k) for k in K) + ",stage\n"); [g.write(",".join(x) + "\n") for x in time]
with open("out/closure.csv", "w") as g: g.write("Oh,t_closure,neck_radius_there,neck_height," + ",".join("beta_%s"%k for k in K) + "," + ",".join("beta_1e-4_%s"%k for k in K) + ",apex_closure,tau_first_jet,r_j_first_jet,beta_first_jet,apex_first_jet\n"); [g.write(",".join(x) + "\n") for x in clos]
pickle.dump(ENDS, open("outer.pkl", "wb"))
