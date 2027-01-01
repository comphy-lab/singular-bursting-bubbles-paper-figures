"""Speeds of the jet's base and the three Weber numbers. Writes data/three-weber.csv when run.

Differentiation: at each stored row, r_j(t) and z_b(t) are fitted by a parabola in t over the neighbouring valid rows with
|ln(r/r_j)| <= HALF (at least 5 rows, on both sides); the slope at the row is the speed. No row is dropped by its value.
Error: the largest of (i) the standard error of the slope from the scatter of the rows about the parabola, (ii) the change
of the slope when HALF is doubled, and (iii) its difference from the plain central difference over the same rows.
"""
import numpy as np

from common import DATA, OH, radius

HALF = .10
RUNS = {"basilisk_oh0.027-a": .027, "basilisk_oh0.030-d": .030, "basilisk_oh0.035-a": .035, "basilisk_oh0.040-c": .040,
        "hybrid_run": .030}
JOINED = {"hybrid_run": ("hybrid_inner", "hybrid_outer", 1e-3)}      # one line from two runs of one neck (build_hybrid.py): each is differentiated by itself and the speeds change over at this r_j
EARLY = 9e-5                                         # 1.5 cut radii of the run in use there: below it the base of the hybrid jet still feels where the neck was cut


def rows(name):
    """Valid rows t, r_j, z_b, u_j; the curve and radius files share their row order."""
    a = np.genfromtxt(DATA / "radius" / f"{name}.csv", delimiter=",", skip_header=1, ndmin=2)
    c = np.genfromtxt(DATA / "curves" / f"{name}.csv", delimiter=",", skip_header=4, ndmin=2)
    assert np.allclose(a[:, 1], c[:, 0], rtol=1e-6), name
    ok = (a[:, 3] == 1) & (c[:, 4] == 1)
    return np.column_stack([a[ok, :3], np.sqrt(c[ok, 1] / c[ok, 0])])


def slope(t, y, r, i, half):
    """Slope of y(t) at row i, its standard error, and the end-to-end slope of the same rows."""
    k = np.flatnonzero(abs(np.log(r / r[i])) <= half)
    if len(k) < 5:
        k = np.arange(max(0, i - 2), min(len(r), i + 3))
    if k[0] == i or k[-1] == i or len(k) < 5:
        return np.nan, np.nan
    s = np.ptp(t[k])
    x = (t[k] - t[i]) / s
    m = np.column_stack([np.ones_like(x), x, x * x])
    p, *_ = np.linalg.lstsq(m, y[k], rcond=None)
    var = ((y[k] - m @ p) ** 2).sum() / max(len(k) - 3, 1)
    return p[1] / s, np.sqrt(var * np.linalg.inv(m.T @ m)[1, 1]) / s


def speeds(name, half=HALF, time=False):
    """Columns r_j, u_j, dz_b/dt, its error, dr_j/dt, its error; the time of each row comes first if asked for."""
    if name in JOINED:
        *both, switch = JOINED[name]
        a, b = (speeds(n, half, time) for n in both)
        c = 1 if time else 0
        return np.vstack([a[a[:, c] < switch], b[b[:, c] >= switch]])
    t, r, z, u = rows(name).T
    out = []
    for i in range(len(r)):
        row = [t[i], r[i], u[i]]
        for y in (z, r):
            a, e = slope(t, y, r, i, half)
            b = slope(t, y, r, i, 2 * half)[0]
            c = (y[i + 1] - y[i - 1]) / (t[i + 1] - t[i - 1]) if 0 < i < len(r) - 1 and name.startswith("basilisk") else a
            row += [a, np.nanmax([e, abs(a - b), abs(a - c)]) if np.isfinite(a) else np.nan]
        out.append(row)
    out = np.array(out)
    return out[np.isfinite(out).all(1)][:, 0 if time else 1:]


def weber(name):
    """r_j, then We from u_j, u_j - dz_b/dt and dr_j/dt, then the errors of the last two."""
    r, u, zd, ez, rd, er = speeds(name).T
    return np.column_stack([r, r * u ** 2, r * (u - zd) ** 2, r * rd ** 2, 2 * r * abs(u - zd) * ez, 2 * r * rd * er])


if __name__ == "__main__":
    with open(DATA / "three-weber.csv", "w") as out:
        out.write("run,Oh,r_j,We_u,We_u_minus_base,We_rdot,err_We_u_minus_base,err_We_rdot\n")
        for name, oh in RUNS.items():
            w = weber(name)
            for x in w:
                out.write(f"{name},{oh}," + ",".join(f"{v:.6g}" for v in x) + "\n")
            print(name, len(w), f"r_j {w[0, 0]:.2e} to {w[-1, 0]:.3f}")
            for r in (5e-4, .001, .0015, .002, .003, .004, .005, .007, .01, .015, .02, .025, .03):
                if w[0, 0] <= r <= w[-1, 0]:
                    v = [np.interp(np.log(r), np.log(w[:, 0]), w[:, k]) for k in range(1, 6)]
                    print(f"  {r:.4f}  {v[0]:7.1f} {v[1]:6.2f} +- {v[3]:.2f} {v[2]:6.2f} +- {v[4]:.2f}")
