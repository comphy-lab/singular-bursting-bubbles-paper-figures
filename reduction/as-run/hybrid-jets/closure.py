"""Closure time t0 of the gas-filled neck at Oh .030, extrapolated from r_n(t) of the stored finite-element collapses. Speed u = -dr_n/dt from the rows themselves; models for the last stretch:
 lin: speed stays at its last value; pow: u ~ r_n^m with m from the last factor of two; quad: r_n = a (t0-t) + b (t0-t)^2 fitted to the last factor of three."""
import glob, os, numpy as np
from scipy.optimize import brentq
I = "RUNS/"
def neck(p):
    a = [l.rstrip("\n").split("\t") for l in open(p)]; h = [x.lstrip("# ") for x in a[0]]; i = [h.index(k) for k in ("time", "r_n")]
    q = np.array([[float(v[j]) for j in i] for v in a[1:] if len(v) == len(h)]); q = q[np.isfinite(q).all(1)]; return q[q[:, 1] == np.minimum.accumulate(q[:, 1])]
def t0(q, end):
    """extrapolated from the rows with r_n >= end"""
    k = q[:, 1] >= end; t, r = q[k].T; s = lambda f: r <= f * r[-1]
    p = np.polyfit(t[s(1.35)] - t[-1], r[s(1.35)], 1); u = -p[0]; lin = t[-1] + r[-1] / u
    x = np.geomspace(r[-1] * 1.02, r[-1] * 2.4, 12); T = np.interp(-x, -r, t); lx = np.log((x[:-1] * x[1:]) ** .5); U = np.abs(np.diff(x) / np.diff(T)); m = np.polyfit(lx, np.log(U), 1); ue = np.exp(np.polyval(m, np.log(r[-1]))); pw = t[-1] + r[-1] / (ue * (1 - m[0]))
    c = np.polyfit(r[s(3)], t[s(3)] - t[-1], 2)[2] + t[-1]
    return dict(r_end=r[-1], t_end=t[-1], u=u, m=m[0], lin=lin, pow=pw, quad=c)
if __name__ == "__main__":
    for n in ("HYBRID_RUNS/runs/N030k20R-machine3", "HYBRID_RUNS/runs/N030k20R-half", "HYBRID_RUNS/runs/N030k10R-set"):
        q = neck(I + n + "/collapse.txt"); d = t0(q, 0); print(n, "rows %d r_n %.3e t %.10f u %.1f m %+.2f | rest of the time: lin %.2e pow %.2e quad %.2e" % (len(q), d["r_end"], d["t_end"], d["u"], d["m"], *(d[k] - d["t_end"] for k in ("lin", "pow", "quad"))))
        for x in (1e-3, 4.92e-4, 1.83e-4, 1.2e-4): 
            if q[-1, 1] < x: print("   r_n %.2e at t %.10f" % (x, np.interp(-x, -q[:, 1], q[:, 0])))
    print("test on necks followed to 2e-5: closure from the rows down to 6e-5 against closure from all rows")
    H = "HYBRID_FIRST/machine1/runs/"
    q1, q2 = neck(I + H + "A3Md-r0271/collapse.txt"), neck(I + "HYBRID_RUNS/runs/D030n/collapse.txt"); print("   joined at t %.10f and %.10f, r_n %.3e and %.3e" % (q1[-1, 0], q2[0, 0], q1[-1, 1], q2[0, 1]))
    q = np.concatenate([q1, q2[q2[:, 1] < q1[-1, 1]]]); a = t0(q1, 0); print("   from 6e-5, time left: lin %.2e pow %.2e quad %.2e" % tuple(a[k] - a["t_end"] for k in ("lin", "pow", "quad")))
    x = np.array([5e-4, 3e-4, 2e-4, 1.5e-4, 1e-4, 8e-5, 6e-5, 5e-5, 4e-5, 3e-5, 2.2e-5]); T = np.interp(-x, -q[:, 1], q[:, 0])
    for v in x: k = abs(np.log(q[:, 1] / v)) < .12; print("   r_n %.1e speed %.1f" % (v, -np.polyfit(q[k, 0] - q[k, 0].mean(), q[k, 1], 1)[0]), "time since 6e-5: %+.2e" % (np.interp(-v, -q[:, 1], q[:, 0]) - a["t_end"]))
    b = t0(q, 0); print("   from 2e-5, counted from 6e-5: lin %.2e pow %.2e quad %.2e, u %.1f m %+.2f" % (*(b[k] - a["t_end"] for k in ("lin", "pow", "quad")), b["u"], b["m"]))
