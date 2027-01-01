# Start it in this folder, where walls.py is, with common/ of this repository on the import path: PYTHONPATH=../../../common python flow.py. It takes fem.py from ../fields and reads
# out/closure.csv (shared/walls/closure.csv). Its folders are RUN below, under H, I and O of walls.py: each needs profiles/ and fields/ of a finite-element run.
"""streamlines and wall angles of the 20-cell collapses from stored finite-element fields. build_a7b.py is not on this machine; the spacing of the lines (one every 0.0075 along the wall from the jet base, points every 0.001) is read off a7b-lines.csv.
Angle: atan2(velocity along the wall away from the axis, velocity towards the gas), taken on the wall itself."""
import csv, glob, json, sys, numpy as np, walls as w
from multiprocessing import Pool
sys.path.insert(0, "../fields"); import fem
BOX = (.063, -.0345, .0905); CL = {x["Oh"]: x for x in csv.DictReader(open("out/closure.csv"))}
RUN = {"0.025": [w.H + "runs/J025k20-cut0.000155", w.H + "runs/J025k20-cut0.000155-t1"], "0.030": [w.H + "runs/J030k20R-cut0.000183", w.I + "TENSION_20_CELLS/runs/sigma1-on"], "0.035": [w.O + "JO035k20-cut6e-5", w.H + "runs/JO035k20-cut6e-5-t1"]}
WANT = {"0.025": .00228381, "0.030": .001319, "0.035": .004554}                 # r_j of the frames whose angles are drawn now
def frames(oh):
    o = []
    for d in RUN[oh]:
        for f in sorted(glob.glob(d + "/profiles/profile_*.txt")):
            h = json.loads(open(f).readline()[2:]); g = f.replace("profiles/profile", "fields/field").replace(".txt", ".npz")
            if h["r_j"]: o.append((h["time"], h["r_j"], h["z_b"], f, g, bool(glob.glob(g))))
    return sorted(o)
def one(a):
    oh, tag, (t, r_j, z_b, prof, field, _) = a; tau = t - float(CL[oh]["t_closure"]); apex = float(CL[oh]["apex_closure"])
    q = np.array([list(map(float, y.split()[:5])) for y in open(prof).read().split("\n")[2:] if y]); q = q[q[:, 0] == q[-1, 0]]; r, z, ur, uz = q[:, 1:].T
    base = np.argmin(np.hypot(r - r_j, z - z_b)); W = slice(base, None); r, z, ur, uz = r[W], z[W], ur[W], uz[W]; s = np.r_[0, np.cumsum(np.hypot(np.diff(r), np.diff(z)))]
    tr, tz = np.gradient(r, s, edge_order=2), np.gradient(z, s, edge_order=2); n = np.hypot(tr, tz); tr, tz = tr / n, tz / n      # along the wall, away from the axis
    ang = np.degrees(np.arctan2(ur * tr + uz * tz, -ur * tz + uz * tr)); top = np.argmax(r > .7); out = []
    for x in r_j * 2 ** (np.arange(400) / 16):
        if x > .59: break
        i = np.argmax(r[:top] >= x) if x > r[0] else 1; k = 0 if x <= r[0] else (x - r[i - 1]) / (r[i] - r[i - 1]); out.append((x, x / r_j, ang[i - 1] + k * (ang[i] - ang[i - 1])))
    F = fem.Field(field); assert abs(F.t - t) < 1e-10; psi, err = F.stream(); L, worst, S = [], 0, .0075
    def direction(p): u = F.at(p[:1], p[1:], F.ur, F.uz)[:, 0]; return -u / np.hypot(*u)
    while True:
        x, y = np.interp(S, s, r), np.interp(S, s, z); a, b = np.interp(S, s, tr), np.interp(S, s, tz); S += .0075
        if x > BOX[0] or y - apex > BOX[2]: break
        p = np.array([x + b * 2e-5, y - a * 2e-5]); line = [p]
        while True:
            h = 1e-3 / 8
            for _ in range(8):
                k1 = direction(p); k2 = direction(p + h / 2 * k1); p = p + h * k2
            if not np.isfinite(p).all() or p[0] > BOX[0] or p[1] - apex < BOX[1] or p[0] < 0 or len(line) > 400: break
            line.append(p)
        line = np.array(line); v = F.at(line[:, 0], line[:, 1], psi)[0]; worst = max(worst, abs(v - v[0]).max() / abs(psi[F.r < .07]).max()); L.append(line - (0, apex))
    keep = (r < .07) & (z < apex + .1); return oh, tag, dict(tau=tau, r_j=r_j, err=err, worst=worst), out, L, prof
if __name__ == "__main__":
    J = []
    for oh in RUN:
        f = frames(oh); print(oh, "stored frames with r_j", len(f), "with field", sum(x[5] for x in f)); g = [x for x in f if x[5]]; J += [(oh, "first", f[0]), (oh, "same", min(g, key=lambda x: abs(np.log(x[1] / WANT[oh]))))]
    with Pool(6) as p: G = p.map(one, J, chunksize=1)
    import pickle; pickle.dump(G, open("flow.pkl", "wb"))
    old = [x for x in csv.DictReader(l for l in open("old-angle-hybrid.csv") if l[0] != "#")]; key = {"0.025": "oh0.025-b", "0.030": "oh0.030-d", "0.035": "oh0.035-a"}
    for oh, tag, h, a, L, prof in G:
        a = np.array(a); print(oh, tag, "tau %.2e r_j %.3e"%(h["tau"], h["r_j"]), "| lines", len(L), "stream function: velocity error %.1e, largest change along a line %.1e of its range"%(h["err"], h["worst"]), prof.split("/")[-3][:0])
        print("    angle at r .001 .002 .005 .01 .02 .03 .05 .08 .1 .16:", np.round(np.interp([.001, .002, .005, .01, .02, .03, .05, .08, .1, .16], a[:, 0], a[:, 2], left=np.nan), 1), "| inside 10 degrees from r/r_j %.2f to r %.3f; largest for 2 r_j to .05: %.1f"%(a[abs(a[:, 2]) < 10][0, 1], a[np.flatnonzero(abs(a[:, 2]) < 10).max(), 0], abs(a[(a[:, 1] >= 2) & (a[:, 0] <= .05), 2]).max()))
        if tag == "same": o = np.array([[float(x["r_over_rj"]), float(x["angle_deg"])] for x in old if x["run"] == key[oh]]); m = o[:, 0] < a[-1, 1]; d = np.interp(o[m, 0], a[:, 1], a[:, 2]) - o[m, 1]; print("    minus the hybrid line now in the figure: largest %.2f at r/r_j %.2f, rms %.2f"%(d[abs(d).argmax()], o[m, 0][abs(d).argmax()], np.sqrt((d ** 2).mean())))
