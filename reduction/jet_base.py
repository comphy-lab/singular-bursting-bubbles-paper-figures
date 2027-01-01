"""Jet base in a saved state of Basilisk C: r_j, z_b, Q_j and We_j. Behind the symbols of Basilisk C in Fig. 4(a,b) and in Fig. 6.

Usage: python jet_base.py DUMP R_LOG Z_LOG
R_LOG, Z_LOG: the jet base in the log of the run at the time of the state. The base is looked for around it, so a few cells more or less do not matter.

The surface is measured in columns of nine cells along z. A parabola through the seven columns round the lowest one gives r_j and z_b.
Q_j is the integral of the axial velocity over the disc r < r_j at z_b, straight between the two rows of cells next to it; We_j = Q_j^2/(pi^2 r_j^3).
Nothing is printed but a reason if the seven columns are not there, if the parabola does not fit, or if gas is on the axis close to the base.
"""
import sys

import numpy as np
from dump import leaves

COLUMNS, TALL = 7, 4.5


def measure(path, r_log, z_log):
    cells = leaves(path, (z_log - .02, z_log + .02, 0., max(.02, 4 * r_log)))[1]
    z, r, dx, f, u = cells[:, :5].T
    here = np.hypot(z - z_log, r - r_log).argmin()
    z_c, r_c, h = z[here], r[here], dx[here]
    if max(abs(z_c - z_log), abs(r_c - r_log)) > 3 * h:
        raise ValueError("no cell at the base of the log")
    axis = r < dx                                     # cells on the axis
    row = axis & (abs(z - z_c) <= dx / 2)
    order = np.argsort(z[axis])
    za, fa = z[axis][order], f[axis][order]
    cut = np.flatnonzero((fa[1:] >= .5) != (fa[:-1] >= .5))
    cut = za[cut] + (.5 - fa[cut]) / (fa[cut + 1] - fa[cut]) * (za[cut + 1] - za[cut])
    if f[row].min() < .99 or (abs(cut - z_c) < 2 * h).any():
        raise ValueError("the surface crosses the axis within two cells of the base")
    line = []
    for k in range(-21, 34):
        m = (abs(r - (r_c + k * h)) < .01 * h) & (abs(z - z_c) < TALL * h) & (dx == h)
        if m.sum() != 9:
            continue
        v = f[m][np.argsort(z[m])]
        if v[0] >= .999 and v[-1] <= .001:
            line.append((r_c + k * h, z_c + (v.sum() - TALL) * h, np.diff(v).max()))
    if not line:
        raise ValueError("no complete column from liquid to gas")
    rt, zt, rise = np.array(line).T
    low = rt[zt.argmin()]
    use = abs(rt - low) <= (COLUMNS // 2 + .01) * h
    if use.sum() != COLUMNS:
        raise ValueError("fewer than seven columns round the base")
    a, b, c = np.polyfit((rt[use] - low) / h, (zt[use] - z_c) / h, 2)
    if a <= 0 or abs(b / (2 * a)) >= 1.5 or rise[use].max() >= .01:
        raise ValueError("no minimum in the seven columns")
    r_j, z_b = low - h * b / (2 * a), z_c + h * (c - b * b / (4 * a))
    if abs(z_b - z_c) >= 1.5 * h:
        raise ValueError("the minimum is away from the base of the log")

    def disc(plane):
        m = (abs(z - plane) < dx / 2) & (r - dx / 2 < r_j)
        area = (np.minimum(r_j, r[m] + dx[m] / 2) ** 2 - (r[m] - dx[m] / 2) ** 2) / 2
        if abs(area.sum() * 2 / r_j ** 2 - 1) > 1e-12:
            raise ValueError("the cells do not cover the disc")
        return u[m] @ area

    below = np.floor((z_b - z_c) / h)
    part = (z_b - z_c) / h - below
    q = (1 - part) * disc(z_c + below * h) + part * disc(z_c + (below + 1) * h)
    return r_j, z_b, 2 * np.pi * q, 4 * q ** 2 / r_j ** 3, r_j / h


if __name__ == "__main__":
    try:
        found = measure(sys.argv[1], *map(float, sys.argv[2:4]))
    except ValueError as reason:
        sys.exit(str(reason))
    print("r_j,z_b,Q_j,We_j,cells_across_r_j")
    print("%.7g,%.7f,%.7g,%.6g,%.4g" % found)
