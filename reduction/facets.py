"""Interface of an axisymmetric Basilisk C run, from the segments that output_facets() writes: walking along the open surface, jet base, neck and corner. All lengths in bubble radii."""
import numpy as np
from scipy.spatial import cKDTree

FACETS, MEAN, DEPTH = 8, 5, .001                                        # neck: least distance from the bulge, facets averaged, least depth
FRACTION, CELLS, WEAK = (.05, .08, .12), (3., 4.5, 7.), .7              # corner: widths of the fit, in units of r_c and of a cell; least curvature times r_c


def segments(path):
    """Segments as an array (n, 2, 2) of (z, r) ends."""
    with open(path) as handle:
        return np.array([line.split() for line in handle if line.strip()], float).reshape(-1, 2, 2)


def crossings(seg, height):
    """Radii at which the segments cut a horizontal plane."""
    z, r = seg[..., 0], seg[..., 1]
    hit = (z.min(1) <= height) & (z.max(1) > height)
    z, r = z[hit], r[hit]
    return r[:, 0] + (height - z[:, 0]) * (r[:, 1] - r[:, 0]) / (z[:, 1] - z[:, 0])


def walk(seg, height, reach=4.):
    """Midpoints (r, z) of the segments in order along the open surface, from the cavity wall at `height` down.

    Each step goes to the nearest segment not yet used that lies ahead, within `reach` times the longest of the last eight.
    Trapped bubbles and drops are separate curves and are never reached.
    """
    mid, size = seg.mean(1)[:, ::-1], np.linalg.norm(seg[:, 0] - seg[:, 1], axis=1)
    on = (seg[..., 0].min(1) <= height) & (seg[..., 0].max(1) > height) & (mid[:, 0] < 1)
    here = np.flatnonzero(on)[mid[on, 0].argmax()]
    tree, used, path, ahead = cKDTree(mid), np.zeros(len(mid), bool), [here], np.array([0., -1.])
    used[here] = True
    while True:
        cell = size[path[-8:]].max()
        near = np.array([k for k in tree.query_ball_point(mid[here], reach * cell) if not used[k]], int)
        step = mid[near] - mid[here]
        near = near[step @ ahead > 0] if len(near) else near
        if not len(near):
            return mid[path]
        here = near[np.linalg.norm(mid[near] - mid[here], axis=1).argmin()]
        used[here] = True
        path.append(here)
        ahead = mid[here] - mid[path[max(-6, -len(path))]]


def base(line):
    """Jet base r_j, z_b: lowest point of a walked surface, from a parabola through the points around it; and the number of these points."""
    r0, z0 = line[line[:, 1].argmin()]
    near = line[(abs(line[:, 0] - r0) < .4 * r0) & (line[:, 1] - z0 < .1 * r0)]
    if len(near) < 6:
        return r0, z0, len(near)
    a, b, c = np.polyfit(near[:, 0] - r0, near[:, 1], 2)
    return r0 - b / (2 * a), c - b * b / (4 * a), len(near)


def surface(seg, z_c):
    """The segments near the closure height z_c, and the walked surface (r, z) that reaches the axis."""
    seg = seg[(seg[..., 1].max(1) < .6) & (abs(seg[..., 0] - z_c).max(1) < .6)]
    size = np.linalg.norm(seg[:, 0] - seg[:, 1], axis=1).max()
    for top in np.arange(.45, .2, -.02):
        line = walk(seg, z_c + top)
        if line[-1, 0] < 3 * size:
            return seg, line
    raise RuntimeError("the walk does not reach the axis")


def curvature(line, w):
    """Arc length and signed curvature in the plane, from quadratic fits of r(s), z(s) over a half width w; not a number within w of an end."""
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(line, axis=0).T))]
    kappa = np.full(len(s), np.nan)
    for i in np.flatnonzero((s > w) & (s < s[-1] - w)):
        a, b = np.searchsorted(s, (s[i] - w, s[i] + w))
        if b - a < 5:
            continue
        x = (s[a:b] - s[i]) / w
        weight = np.sqrt(np.clip(1 - abs(x) ** 3, 0, 1) ** 3)
        c = np.linalg.lstsq(np.column_stack([np.ones_like(x), x, x * x]) * weight[:, None], line[a:b] * weight[:, None], rcond=None)[0]
        (r1, z1), (r2, z2) = c[1] / w, 2 * c[2] / w ** 2
        kappa[i] = -(r1 * z2 - z1 * r2) / (r1 * r1 + z1 * z1) ** 1.5
    return s, kappa


def corners(line, w, r_c):
    """Local maxima of |curvature|: r, z, curvature, strongest first."""
    s, kappa = curvature(line, w)
    out, size = [], np.where(np.isfinite(kappa), abs(kappa), 0)
    for i in np.flatnonzero((size * r_c > WEAK) & (line[:, 0] < 3 * r_c)):
        a, b = np.searchsorted(s, (s[i] - w, s[i] + w))
        if size[i] < size[a:b].max():
            continue
        near = np.flatnonzero((abs(s - s[i]) < .5 * w) & (size > 0))
        x, y = 0., kappa[i]
        if len(near) >= 5:
            p = np.polyfit(s[near] - s[i], kappa[near], 2)
            if p[0] * kappa[i] < 0 and abs(p[1]) < abs(w * p[0]):
                x, y = -p[1] / (2 * p[0]), p[2] - p[1] ** 2 / (4 * p[0])
        out.append((np.interp(s[i] + x, s, line[:, 0]), np.interp(s[i] + x, s, line[:, 1]), y))
    return sorted(out, key=lambda q: -abs(q[2]))


def corner_candidates(seg, z_c):
    """Corners of the cavity wall in one frame before closure, strongest first."""
    seg, line = surface(seg, z_c)
    r_c = crossings(seg, z_c).max()
    size = np.linalg.norm(seg[:, 0] - seg[:, 1], axis=1)[(seg[:, 0, 1] < 2 * r_c) & (abs(seg[:, 0, 0] - z_c) < 2 * r_c)]
    return corners(line, max(FRACTION[1] * r_c, CELLS[1] * np.percentile(size, 90) / 1.2), r_c)
