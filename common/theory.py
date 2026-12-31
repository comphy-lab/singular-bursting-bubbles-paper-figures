"""Inviscid conical-focusing law: beta is the cone's half-angle to the axis, alpha = 1/(2 - nu)."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import eval_legendre


def nu(beta):
    """Lowest root of P_nu(-cos beta) = 0."""
    x = -np.cos(np.radians(beta))
    grid = np.linspace(1e-4, 1.2, 400)
    value = eval_legendre(grid, x)
    k = np.flatnonzero(value[:-1] * value[1:] < 0)[0]
    return brentq(lambda n: eval_legendre(n, x), grid[k], grid[k + 1])


def alpha(beta):
    return 1 / (2 - nu(beta))
