"""Reads the leaves of a Basilisk C dump of an axisymmetric two-phase run and samples them on square pixels: the input of fig02-phenomenology/snapshot.py.

Usage: python dump.py DUMP FACETS.txt Z_MIN Z_MAX R_MAX PIXEL FIELD.npz
The first direction of the run is z, the second r. Velocity is not a number in pixels with less than half liquid.
"""
import struct
import sys

import facets
import numpy as np


def leaves(path, box):
    """Leaves that touch box = (z_min, z_max, r_min, r_max): time, and one row per leaf with z, r (centre), width, f, u_z, u_r."""
    raw = np.fromfile(path, dtype=np.uint8)
    head = raw[:4096].tobytes()
    t, n, _, _ = struct.unpack_from("<dqii", head)
    off, names = 56, []
    for _ in range(n):
        m = struct.unpack_from("<I", head, off)[0]
        names.append(head[off + 4:off + 4 + m].decode())
        off += 4 + m
    z0, r0, _, side = struct.unpack_from("<4d", head, off)
    off += 32
    rec = np.frombuffer(raw, offset=off, dtype=np.dtype(
        {"names": ["flag"] + names, "formats": ["<u4"] + ["<f8"] * n, "offsets": [0] + [4 + 8 * k for k in range(n)], "itemsize": 4 + 8 * n}))
    size = rec["size"].astype(np.int64)
    if size[0] != len(rec):
        raise RuntimeError("the size of the tree does not match the file")
    pos, z, r, h, out = np.zeros(1, np.int64), np.array([z0]), np.array([r0]), side, []
    while len(pos):
        keep = (z < box[1]) & (z + h > box[0]) & (r < box[3]) & (r + h > box[2])
        pos, z, r = pos[keep], z[keep], r[keep]
        leaf = size[pos] == 1
        p = pos[leaf]
        out.append(np.column_stack([z[leaf] + h / 2, r[leaf] + h / 2, np.full(len(p), h), rec["f"][p], rec["u.x"][p], rec["u.y"][p]]))
        pos, z, r, h = pos[~leaf], z[~leaf], r[~leaf], h / 2
        child, kids = pos + 1, []
        for dz in (0, h):                            # children are stored in the order (z, r)
            for dr in (0, h):
                kids.append((child, z + dz, r + dr))
                child = child + size[np.minimum(child, len(size) - 1)]
        if len(pos):
            pos, z, r = (np.concatenate(v) for v in zip(*kids))
    return t, np.concatenate(out)


def sample(cells, box, dx):
    """z, r (centres of the pixels) and the means of f, u_z, u_r over them, weighted by the exact overlap of leaf and pixel."""
    nz, nr = round((box[1] - box[0]) / dx), round((box[3] - box[2]) / dx)
    total, weight = np.zeros((3, nz * nr)), np.zeros(nz * nr)
    for h in np.unique(cells[:, 2]):
        c = cells[cells[:, 2] == h]
        z, r = (c[:, 0] - h / 2 - box[0]) / dx, (c[:, 1] - h / 2 - box[2]) / dx
        iz, ir, n = np.floor(z).astype(int), np.floor(r).astype(int), int(np.ceil(h / dx)) + 1
        for a in range(n):
            oz = np.minimum(z + h / dx, iz + a + 1) - np.maximum(z, iz + a)
            for b in range(n):
                w = np.maximum(oz, 0) * np.maximum(np.minimum(r + h / dx, ir + b + 1) - np.maximum(r, ir + b), 0)
                ok = (w > 0) & (iz + a >= 0) & (iz + a < nz) & (ir + b >= 0) & (ir + b < nr)
                k = (iz[ok] + a) * nr + ir[ok] + b
                weight += np.bincount(k, w[ok], nz * nr)
                for m in range(3):
                    total[m] += np.bincount(k, w[ok] * c[ok, 3 + m], nz * nr)
    with np.errstate(invalid="ignore"):
        field = (total / weight).reshape(3, nz, nr)
    return box[0] + (np.arange(nz) + .5) * dx, box[2] + (np.arange(nr) + .5) * dx, *field


if __name__ == "__main__":
    path, surface, *numbers, target = sys.argv[1:]
    z0, z1, r1, dx = map(float, numbers)
    box = z0, z1, 0., r1
    z, r, f, uz, ur = sample(leaves(path, box)[1], box, dx)
    gas = f < .5
    np.savez_compressed(target, z=z, r=r, uz=np.where(gas, np.nan, uz), ur=np.where(gas, np.nan, ur), seg=facets.segments(surface))
