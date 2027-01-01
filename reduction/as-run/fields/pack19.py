"""Package: velocities rounded to 12 and psi to 16 binary digits (float32), all else as built. Checks the flux through the base again from the packed files."""
import csv, glob, json, os, shutil
import numpy as np
P = "pkg/fig19/"; shutil.rmtree("pkg", ignore_errors=True); os.makedirs(P)
def rnd(a, b): m, e = np.frexp(a.astype("f8")); return np.ldexp(np.round(m * 2 ** b) / 2 ** b, e).astype("f4")
SEL = ["rn1e-2", "rn1e-4", "rj1e-4", "rj1e-3", "rj5e-3", "rj1e-2", "lc5e-4-rn1e-2", "lc5e-4-rj1e-2"]; R = []
for n in SEL:
    for c in json.load(open(f"data/info-{n}.json")):
        d = dict(np.load(f"data/fig19/{n}-{c['view']}.npz")); o = dict(d)
        for k, b in (("uz", 12), ("ur", 12), ("psi", 16)): o[k] = rnd(d[k], b)
        name = ("zoom-" if c["view"] == "wide" else "near-") + n + ".npz"; np.savez_compressed(P + name, **o); y = np.load(P + name); g = np.nan
        for k in d: assert np.array_equal(np.isnan(d[k]), np.isnan(y[k])) and (np.isnan(d[k]).all() or np.nanmax(abs(y[k].astype("f8") - d[k])) <= 2.5e-4 * np.nanmax(abs(d[k]))), (n, k)
        px = c["pixel"]
        if np.isfinite(c["r_j"]) and c["r_j"] / px >= 10: q = np.interp(c["r_j"], y["r"] + px / 2, np.cumsum(np.nan_to_num(y["uz"][int((c["z_b"] - c["box"][0]) / px)]) * y["r"] * px)); g = 100 * (2 * q / c["r_j"] ** 2 / c["v_j"] - 1)
        f = lambda v, s="%.6g": "" if v is None or not np.isfinite(v) else s % v
        R.append([name, "%.1e" % c["l_c"], "%.5e" % c["tau"], f(c["r_n"]), f(c["r_j"]), f(c["v_j"]), f(c["We_j"], "%.2f"), f(c["Re_j"], "%.3f"), f(c["z_b"], "%.7f"), f(c["z_n"], "%.7f"), *("%.7g" % b for b in c["box"]), "%.5g" % px, "%d x %d" % tuple(c["shape"]), f(g, "%+.2f")])
with open(P + "frames.csv", "w", newline="") as out: w = csv.writer(out); w.writerow("file l_c tau r_n r_j v_j We_j Re_j z_b z_n z_min z_max r_min r_max pixel rows_z_x_columns_r flux_from_pixels_minus_v_j_percent".split()); w.writerows(R)
shutil.copy("preview19.png", P); open(P + "README.txt", "w").write("""Frames without gas, Oh 0.030, for the ideal-jet figure (31 December 2026).
Units: length R, speed (sigma_0/(rho R))^(1/2), time (rho R^3/sigma_0)^(1/2); tau counts from the neck cut of the run in question.
zoom-*.npz: the wide window of the earlier frames (z -1.72 to -0.82, r to 0.58, pixel 0.0025). near-*.npz: close-ups, r from 0 to 12 a, z over 18.6 a with the jet base (or neck) at 36 % of the height, a = r_j (or r_n) as stored; 600 pixels in r (1200 mirrored).
Keys as before: z, r (pixel centres), f, uz, ur, psi [z, r], seg [n, 2 points, (z, r)]. Added: t, tau, r_j, z_b, v_j, r_n, z_n, Oh, l_c. Velocities rounded to 12, psi to 16 binary digits.
All frames without 'lc5e-4' in the name come from one run, cut at l_c 1.5e-5. The two with it come from the run cut at 5e-4, the one of the earlier frames (r_n .0104, r_j .0098, .0282).
At r_j 1.007e-4 the jet is a bump: its top is 1.2 r_j above the base. Tips at r_j .005 are partly numerical (thin tops are cut off by the solver); do not read tip height.
frames.csv: the numbers per file. preview19.png: contact sheet, for checking only.
""")
for r in R: print(*r[:8], r[-1])
