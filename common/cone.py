"""Cone fitted to the wall of a cavity."""
import numpy as np
from scipy.optimize import linprog


def fit(r, z):
    """Semiangle in degrees, height of the apex, and the largest relative radial miss of the cone r = (z - z0) tan(beta), which the fit makes as small as possible."""
    ref = z.min()
    x = np.column_stack([z - ref, np.ones_like(r)])
    m, c, miss = linprog([0, 0, 1], np.r_[np.c_[x, -r], np.c_[-x, -r]], np.r_[r, -r], bounds=[(0, None), (None, None), (0, None)]).x
    return np.degrees(np.arctan(m)), ref - c / m, miss
