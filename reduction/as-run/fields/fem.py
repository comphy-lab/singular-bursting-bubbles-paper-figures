"""Read one stored field of the gas-free finite-element run and sample it (read only).

The solver stores P2 triangles, each split into 4 sub-triangles. Velocities are evaluated with the P2 shape functions.
psi: axisymmetric (Stokes) stream function, u_z = (1/r) dpsi/dr, u_r = -(1/r) dpsi/dz, psi = 0 on the axis.
It is the P2 function whose velocity is nearest to the stored one in the energy norm over the whole liquid:
minimise int |(1/r) curl psi - u|^2 r dr dz. The volume flux through any surface spanned by a circle (r, z) is 2 pi psi(r, z).
"""
import json

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sl
from matplotlib.tri import Triangulation

A1, B1, A2, B2 = .445948490915965, .108103018168070, .091576213509771, .816847572980459
QP = np.array([[A1, A1], [B1, A1], [A1, B1], [A2, A2], [B2, A2], [A2, B2]])
QW = np.array([.223381589678011] * 3 + [.109951743655322] * 3) / 2
CORNERS = np.array([[0, 0], [1, 0], [0, 1], [.5, 0], [.5, .5], [0, .5]])     # reference places of the 6 nodes


def shape(s, t):
    l = 1 - s - t
    n = np.array([l * (2 * l - 1), s * (2 * s - 1), t * (2 * t - 1), 4 * l * s, 4 * s * t, 4 * t * l])
    ds = np.array([1 - 4 * l, 4 * s - 1, 0 * s, 4 * (l - s), 4 * t, -4 * t])
    dt = np.array([1 - 4 * l, 0 * s, 4 * t - 1, -4 * s, 4 * s, 4 * (l - t)])
    return n, ds, dt


class Field:
    def __init__(self, path):
        with np.load(path) as d:
            self.t, self.tau = float(d["time"]), float(d["tau"])
            self.r, self.z, self.ur, self.uz = (d[k].astype(float) for k in ("x", "y", "ur", "uz"))
            self.tri = d["tri"]
        g = self.tri.reshape(-1, 4, 3)
        self.e = np.stack([g[:, 0, 2], g[:, 1, 1], g[:, 3, 2], g[:, 0, 1], g[:, 2, 1], g[:, 0, 0]], 1)
        assert (g[:, 1, 0] == self.e[:, 5]).all() and (g[:, 2, 2] == self.e[:, 1]).all() and (g[:, 1, 2] == self.e[:, 3]).all()
        self.n = len(self.r)
        # reference coordinates of the corners of the 4 sub-triangles
        local = np.zeros((len(self.e), 12), int)
        for k in range(6):
            local[g.reshape(-1, 12) == self.e[:, [k]]] = k
        self.ref = CORNERS[local].reshape(-1, 3, 2)
        ed = np.concatenate([self.e[:, [0, 1, 3]], self.e[:, [1, 2, 4]], self.e[:, [2, 0, 5]]])
        _, i, m = np.unique(np.sort(ed[:, :2], 1), axis=0, return_index=True, return_counts=True)
        b = ed[i[m == 1]]
        axis = self.r[b].max(1) < 1e-7
        far = (self.r[b].min(1) > 9.99) | (self.z[b].max(1) < -5.99)
        self.axis, self.surface = np.unique(b[axis]), b[~axis & ~far]
        self.finder = Triangulation(self.r, self.z, self.tri).get_trifinder()

    def segments(self):
        """Free surface as segments, (n, 2, 2), last index (z, r), as the facets of Fig. 2. Each P2 edge gives 8 chords."""
        s = np.linspace(0, 1, 9)
        n = np.array([(1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)])
        z, r = self.z[self.surface] @ n, self.r[self.surface] @ n
        p = np.stack([z, r], -1)
        return np.stack([p[:, :-1], p[:, 1:]], 2).reshape(-1, 2, 2)

    def at(self, r, z, *values):
        """P2 values at points; NaN outside the liquid."""
        r, z = np.broadcast_arrays(np.asarray(r, float), np.asarray(z, float))
        k = np.asarray(self.finder(r.ravel(), z.ravel()))
        out = np.full((len(values), r.size), np.nan)
        ok = k >= 0
        t = self.tri[k[ok]]
        x, y = self.r[t], self.z[t]
        px, py = r.ravel()[ok], z.ravel()[ok]
        det = (x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0])
        a = ((px - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (py - y[:, 0])) / det
        b = ((x[:, 1] - x[:, 0]) * (py - y[:, 0]) - (px - x[:, 0]) * (y[:, 1] - y[:, 0])) / det
        q = np.einsum("kc,kcd->kd", np.column_stack([1 - a - b, a, b]), self.ref[k[ok]])
        n = shape(q[:, 0], q[:, 1])[0]
        e = self.e[k[ok] // 4]
        for m, v in enumerate(values):
            out[m, ok] = np.einsum("ik,ki->k", n, v[e])
        return out.reshape((len(values),) + r.shape)

    def stream(self):
        """psi at the nodes, and the relative error of its velocity in the energy norm (whole liquid)."""
        n, ds, dt = shape(QP[:, 0], QP[:, 1])
        X, Y = self.r[self.e], self.z[self.e]
        xs, xt, ys, yt = X @ ds, X @ dt, Y @ ds, Y @ dt
        j = xs * yt - xt * ys
        gr = (yt[:, None] * ds[None] - ys[:, None] * dt[None]) / j[:, None]
        gz = (-xt[:, None] * ds[None] + xs[:, None] * dt[None]) / j[:, None]
        w, rq = abs(j) * QW, X @ n
        ur, uz = self.ur[self.e] @ n, self.uz[self.e] @ n
        k = np.einsum("eiq,ejq,eq->eij", gr, gr, w / rq) + np.einsum("eiq,ejq,eq->eij", gz, gz, w / rq)
        f = np.einsum("eiq,eq->ei", gr, uz * w) - np.einsum("eiq,eq->ei", gz, ur * w)
        i = np.repeat(self.e, 6, 1).ravel()
        m = sp.csr_matrix((k.ravel(), (i, np.tile(self.e, (1, 6)).ravel())), (self.n, self.n))
        rhs = np.bincount(self.e.ravel(), f.ravel(), self.n)
        free = np.setdiff1d(np.arange(self.n), self.axis)
        psi = np.zeros(self.n)
        psi[free] = sl.splu(m[free][:, free].tocsc()).solve(rhs[free])
        pz = np.einsum("ei,eiq->eq", psi[self.e], gr) / rq
        pr = -np.einsum("ei,eiq->eq", psi[self.e], gz) / rq
        error = np.sqrt((((pz - uz) ** 2 + (pr - ur) ** 2) * w * rq).sum() / ((uz ** 2 + ur ** 2) * w * rq).sum())
        return psi, float(error)


def profile(path):
    """Header and chains (chain, r, z, u_r, u_z) of the free surface as the solver stored it."""
    with open(path) as f:
        head = json.loads(f.readline()[2:])
    return head, np.loadtxt(path, ndmin=2)
