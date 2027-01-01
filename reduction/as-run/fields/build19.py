"""Frames for the ideal-jet figure (Fig. 19 of the draft, 31 Dec 2026). Stored data only. Usage: build19.py [name ...]
Reads with fem.py and samples with build.py (same keys as before: z, r, f, uz, ur, seg, psi). Close-up: r from 0 to 12 a, z over 18.6 a, a = r_n or r_j as stored, 600 pixels in r."""
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import build as B
from fem import Field, profile
S = B.BF / "oh0p03-series-01-smallcut/fine-rc1p5e-5-v4"; C = B.BF / "oh0p03-series-01-smallcut/fine-rc5e-4-rj0p3-v2"; J = B.P / "B5-on"
TC = {"S": .45766535946792103, "C": B.T_CUT, "J": B.T_CUT}; LC = {"S": 1.5e-5, "C": 5e-4, "J": 5e-4}; DIR = {"S": S, "C": C, "J": J}
W, PX, H, LOW = 12., 600, 18.6, .36       # half-width and height in units of a, pixels in r, share of the height below the base or the neck
FR = json.load(open(HERE / "frames.json"))
def one(name):
    q = FR[name]; run, k = q["run"], q["field"]; f = Field(DIR[run] / "fields" / f"field_{k:05d}.npz"); head, chain = profile(DIR[run] / "profiles" / f"profile_{k:05d}.txt")
    assert abs(head["time"] - f.t) < 1e-12; psi, err = f.stream(); post = head["phase"] == "post"; tau = f.t - TC[run]
    g = lambda n: float(head[n]) if head.get(n) is not None else np.nan
    rj, zb, vj = (g(n) if post else np.nan for n in ("r_j", "z_b", "V_j")); rn, zn = (np.nan if post else g(n) for n in ("r_n", "z_n")); a, zr = (rj, zb) if post else (rn, zn)
    seg = f.segments(); out = []
    for kind in q["kinds"]:
        if kind == "close":
            d = W * a / PX; n = round(H * a / d); z0 = zr - LOW * n * d; B.BOX["close"] = (z0, z0 + n * d, 0., W * a); B.DX["close"] = d
        G = B.grid(f, psi, kind); b = B.BOX[kind]; m = .1 * (b[3] - b[2]); near = ((seg[..., 0] > b[0] - m) & (seg[..., 0] < b[1] + m) & (seg[..., 1] < b[3] + m)).any(1)
        for key in ("f", "uz", "ur", "psi"): G[key] = G[key].astype("f4")
        np.savez_compressed(HERE / "data/fig19" / f"{name}-{'wide' if kind == 'zoom' else kind}.npz", **G, seg=seg[near], t=f.t, tau=tau, r_j=rj, z_b=zb, v_j=vj, r_n=rn, z_n=zn, Oh=B.OH, l_c=LC[run])
        c = dict(name=name, view="wide" if kind == "zoom" else kind, run=run, field=k, l_c=LC[run], tau=tau, r_n=rn, z_n=zn, r_j=rj, z_b=zb, v_j=vj, We_j=rj * vj * vj, Re_j=rj * vj / B.OH, box=b, pixel=B.DX[kind], shape=G["uz"].shape, psi_err_percent=100 * err, umax=float(np.nanmax(np.hypot(G["uz"], G["ur"]))), seg=int(near.sum()))
        if post and rj / B.DX[kind] >= 10:
            row = int((zb - b[0]) / B.DX[kind]); d = B.DX[kind]; qf = np.interp(rj, G["r"] + d / 2, np.cumsum(np.nan_to_num(G["uz"][row]) * G["r"] * d)); c["v_j_grid_percent"] = 100 * (2 * qf / rj ** 2 / vj - 1)
        if post:
            x, w = np.polynomial.legendre.leggauss(200); r = .5 * rj * (x + 1); uz, = f.at(r, zb, f.uz); c["v_j_field_percent"] = 100 * (np.nansum(rj * w * uz * r) / rj ** 2 / vj - 1)
        else: s = f.surface.ravel(); i = np.hypot(f.r[s] - rn, f.z[s] - zn).argmin(); c["neck_node_distance_over_r_n"] = float(np.hypot(f.r[s][i] - rn, f.z[s][i] - zn) / rn)
        out.append(c)
    json.dump(out, open(HERE / "data" / f"info-{name}.json", "w"), indent=1, default=float); print(name, "tau %.4e r_n %.5g r_j %.5g v_j %.5g z %.5f" % (tau, rn, rj, vj, zr), {k: round(v, 3) for k, v in out[-1].items() if "percent" in k or "over" in k}, flush=True)
if __name__ == "__main__":
    for n in sys.argv[1:] or FR: one(n)
