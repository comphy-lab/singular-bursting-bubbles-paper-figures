"""Frames and curves of the gas-free bubble at Oh .030 for the new Fig. 21. Usage: build.py (about 1 min, one core). Stored data only.

Writes data/fig21-frames.json (pick list in the form of m2-frames.json), data/fig21/<kind>-<run>-<t>.npz (keys of fig2.py: z, r, f, uz, ur, seg;
plus psi and the scalars), data/fig21/interface-*.csv, data/fig21/mesh-*.npz (native mesh), data/we-*.csv and data/checks.csv.
"""
import csv
import json
from pathlib import Path

import numpy as np

from fem import Field, profile

HERE = Path(__file__).resolve().parent
OUT = HERE / "data"
BF = Path("RUNS_GASFREE/bursting-fem")
MOVED = Path("ARCHIVE/bursting-fem")   # the large text logs of BF live here
P = Path("WORK_A/P/runs")
F = Path("WORK_A/F/curves")
RUN = {"collapse": BF / "oh0p03-series-01/fine", "closing": BF / "oh0p03-series-01-smallcut/fine-rc5e-4-rj0p3-v2", "B5-on": P / "B5-on"}
T_CUT, OH = 0.45766493747117504, .03
BOX = {"tall": (-2.15, 1.75, 0., 1.44), "zoom": (-1.72, -.82, 0., .58),      # the windows of fig2.py
       "near": (-1.65, -1.47, 0., .116)}                                      # added: one fifth of "zoom", for the frames whose r_n or r_j is a few pixels wide there
DX = {"tall": .008, "zoom": .0025, "near": .0005}
SUB = 4
FRAMES = [("zoom", "closing", 20, "r_n 0.01"), ("zoom", "B5-on", 1, "just after the cut"), ("zoom", "B5-on", 67, "r_j 0.005"), ("zoom", "B5-on", 74, "r_j 0.01"),
          ("zoom", "B5-on", 86, "r_j 0.03"),
          ("zoom", "B5-on", 85, "r_j 0.03, last output before the tip was cut off"),       # alternative for the fifth
          ("near", "closing", 20, "r_n 0.01"), ("near", "B5-on", 1, "just after the cut"), ("near", "B5-on", 67, "r_j 0.005"), ("near", "B5-on", 74, "r_j 0.01")]


def columns(path, *names):
    if not path.exists():
        path = MOVED / path.relative_to(BF)
    with open(path) as f:
        head = f.readline().lstrip("# ").rstrip("\n").split("\t")
    return np.genfromtxt(path, skip_header=1, usecols=[head.index(n) for n in names])


def grid(field, psi, kind):
    """Pixel means over the liquid part of each pixel, SUB x SUB points; NaN where no point is liquid."""
    z0, z1, r0, r1 = BOX[kind]
    d = DX[kind]
    nz, nr = round((z1 - z0) / d), round((r1 - r0) / d)
    s = (np.arange(SUB) + .5) / SUB * d
    z, r = (z0 + d * np.arange(nz)[:, None] + s).ravel(), (r0 + d * np.arange(nr)[:, None] + s).ravel()
    v = field.at(r[None], z[:, None], field.uz, field.ur, psi).reshape(3, nz, SUB, nr, SUB)
    inside = np.isfinite(v[0]).sum((1, 3))
    with np.errstate(invalid="ignore"):
        uz, ur, ps = (np.where(np.isfinite(a), a, 0).sum((1, 3)) / inside for a in v)
    return dict(z=z0 + (np.arange(nz) + .5) * d, r=r0 + (np.arange(nr) + .5) * d, f=inside / SUB ** 2, uz=uz, ur=ur, psi=ps)


def distance(points, seg):
    """Largest distance of the points from the segments."""
    a, b = seg[:, 0], seg[:, 1]
    e = b - a
    worst = 0.
    for p in points:
        s = np.clip(((p - a) * e).sum(1) / (e ** 2).sum(1), 0, 1)
        worst = max(worst, np.hypot(*(a + s[:, None] * e - p).T).min())
    return worst


def main():
    (OUT / "fig21").mkdir(parents=True, exist_ok=True)
    picks, checks = [], []
    logs = {k: columns(p / "collapse.txt", "step", "time", "z_tip", "uz_tip", "r_j", "z_b", "V_j", "r_n") for k, p in RUN.items()}
    for kind, run, k, target in FRAMES:
        source = RUN[run] / "fields" / f"field_{k:05d}.npz"
        field = Field(source)
        head, chain = profile(RUN[run] / "profiles" / f"profile_{k:05d}.txt")
        assert abs(head["time"] - field.t) < 1e-12
        psi, error = field.stream()
        tau = field.tau if run == "B5-on" else field.t - T_CUT
        post = run == "B5-on"
        rj, zb, vj = (float(head[n]) if post and head[n] else np.nan for n in ("r_j", "z_b", "V_j"))
        rn = float(head["r_n"]) if not post and head["r_n"] else np.nan
        seg = field.segments()
        name = f"{kind}-{run}-{field.t:.6f}"
        g = grid(field, psi, kind)
        box = BOX[kind]
        near = ((seg[..., 0] > box[0] - .05) & (seg[..., 0] < box[1] + .05) & (seg[..., 1] < box[3] + .05)).any(1)
        np.savez_compressed(OUT / "fig21" / f"{name}.npz", **g, seg=seg[near], t=field.t, tau=tau, r_j=rj, z_b=zb, v_j=vj, r_n=rn, Oh=OH)
        np.savez_compressed(OUT / "fig21" / f"mesh-{run}-{field.t:.6f}.npz", r=field.r, z=field.z, ur=field.ur, uz=field.uz, psi=psi, tri=field.tri, t=field.t, tau=tau)
        with open(OUT / "fig21" / f"interface-{run}-{field.t:.6f}.csv", "w") as out:
            out.write("chain,r,z,u_r,u_z\n")
            np.savetxt(out, chain, fmt=("%d", "%.10e", "%.10e", "%.8e", "%.8e"), delimiter=",")
        # checks
        surface = np.unique(field.surface)
        c = dict(frame=name, target=target, tau=f"{tau:.6e}", r_j=f"{rj:.6g}", r_n=f"{rn:.6g}", z_b=f"{zb:.6g}", v_j_stored=f"{vj:.6g}")
        if np.isfinite(rj):
            x, w = np.polynomial.legendre.leggauss(200)
            r = .5 * rj * (x + 1)
            uz, = field.at(r, zb, field.uz)
            c["v_j_field_percent"] = f"{100 * ((rj * w * uz * r).sum() / rj ** 2 / vj - 1):+.4f}"
            s = surface[np.hypot(field.r[surface] - rj, field.z[surface] - zb).argsort()[:2]]
            c["v_j_psi_percent"] = f"{100 * (np.mean(2 * psi[s] / field.r[s] ** 2) / vj - 1):+.3f}"
            row, wide = int((zb - box[0]) / DX[kind]), rj / DX[kind]
            if wide >= 10:
                q = np.interp(rj, g["r"] + DX[kind] / 2, np.cumsum(np.nan_to_num(g["uz"][row]) * g["r"] * DX[kind]))
                c["v_j_grid_percent"] = f"{100 * (2 * q / rj ** 2 / vj - 1):+.3f}"
        c["axis_u_r_max_over_u_max"] = f"{abs(field.ur[field.axis]).max() / np.hypot(field.ur, field.uz).max():.2e}"
        c["axis_psi_max"] = f"{abs(psi[field.axis]).max():.1e}"
        c["psi_velocity_error_percent"] = f"{100 * error:.2f}"
        pts = chain[:, [2, 1]]
        c["interface_to_field_edge_max"] = f"{distance(pts, seg):.1e}"
        ends = field.at(chain[:, 1] , chain[:, 2], field.uz)
        if run in logs:
            log = logs[run]
            i = abs(log[:, 1] - field.t).argmin()
            tip = surface[field.r[surface] < 1e-9]
            tip = tip[field.z[tip].argmin()] if len(tip) and np.isnan(rj) else (tip[field.z[tip].argmax()] if len(tip) else None)
            if tip is not None:
                c["tip_z_minus_log"] = f"{field.z[tip] - log[i, 2]:+.1e}"
                c["tip_speed_percent"] = f"{100 * (field.uz[tip] / log[i, 3] - 1):+.3f}" if log[i, 3] else ""
        speed = np.hypot(g["ur"], g["uz"])
        c["largest_speed_in_window"] = f"{np.nanmax(speed):.4g}"
        checks.append(c)
        picks.append(dict(row="030", run=run, field=k, kind=kind, target=target, t=round(field.t, 6), tau=tau, Oh=OH, r_j=None if np.isnan(rj) else rj, r_n=None if np.isnan(rn) else rn, path=str(source)))
        print(*(f"{a}={b}" for a, b in c.items()), flush=True)
    json.dump(picks, open(OUT / "fig21-frames.json", "w"), indent=1)
    keys = list(dict.fromkeys(k for c in checks for k in c))
    with open(OUT / "checks.csv", "w", newline="") as out:
        w = csv.DictWriter(out, keys)
        w.writeheader()
        w.writerows(checks)


def curves():
    def write(name, note, a):
        with open(OUT / name, "w") as out:
            out.write(note + "tau,r_j,v_j,We_j,Re_j,z_b,valid\n")
            for tau, r, v, zb, ok in a:
                out.write(f"{tau:.8e},{r:.8e},{v:.6f},{r * v * v:.6f},{r * v / OH:.5f},{zb:.7f},{int(ok)}\n")

    def free(path, first):
        a = columns(path / "collapse.txt", "tau", "r_j", "V_j", "z_b")
        a = a[np.isfinite(a).all(1) & (a[:, 2] > 0)]
        later = np.append(np.minimum.accumulate(a[::-1, 1])[::-1][1:], np.inf)
        a = a[a[:, 1] < later]
        return np.column_stack([a, a[:, 1] >= first])
    note = "# Oh 0.030, WITHOUT gas, neck cut at {} R, tau from the cut. valid = 0: start-up, r_j below 1.5 cut radii.\n"
    main_run = free(P / "B5-on", 7.5e-4)
    write("we-without-gas.csv", note.format("5e-4"), main_run)
    small = {"1.5e-4": "fine-rc1p5e-4-rj0p3-v4", "1.5e-5": "fine-rc1p5e-5-v4"}
    for cut, name in small.items():
        a = free(BF / "oh0p03-series-01-smallcut" / name, 1.5 * float(cut))
        write(f"we-without-gas-cut{cut}.csv", note.format(cut), a)
        b = a[a[:, 4] == 1]
        we = b[:, 1] * b[:, 2] ** 2
        print(f"cut {cut}: valid from {b[0, 1]:.3e} to {b[-1, 1]:.3e}; largest We_j {we.max():.1f} at r_j {b[we.argmax(), 1]:.3e}, Re_j {b[we.argmax(), 1] * b[we.argmax(), 2] / OH:.1f}")
    g1 = np.genfromtxt(F / "fig4-20cells-030.csv", delimiter=",", skip_header=1)
    g2 = np.genfromtxt(F / "fig4-20cells-030-to-rj1.csv", delimiter=",", skip_header=1)[:, [3, 4, 5]]
    g = np.vstack([g1[:, :3], g2[g2[:, 1] > g1[-1, 1]]])
    write("we-with-gas.csv", "# Oh 0.030, WITH gas, 20 cells per radius of curvature in the collapse, neck cut at 1.83e-4 R: the line of Fig. 4. tau from its own cut. z_b not in the source table.\n",
          np.column_stack([g, np.full(len(g), np.nan), np.ones(len(g))]))
    b = main_run[main_run[:, 4] == 1]
    print("without gas", len(main_run), "rows,", len(b), "valid,", b[0, 1], "to", b[-1, 1], "| with gas", len(g), g[0, 1], "to", g[-1, 1])


if __name__ == "__main__":
    curves()
    main()
