"""Jets of acoustically driven bubbles (Figs. 7 and F1): the measured points and the inertial law, V_j = C_M (sigma/(rho h_c))^(1/2) r_h^((alpha-1)/alpha) with r_h = |h - h_c|/h_c."""
import numpy as np

from shared import SHARED, columns, rows

H_C, RHO, SIGMA, MU, ALPHA = 20., 1e3, .072, 1e-3, .654250895984802      # h_c in micrometres, the others in SI units
V_C = np.sqrt(SIGMA / (RHO * H_C * 1e-6))      # capillary speed (sigma/(rho h_c))^(1/2), m/s
H, V = columns(rows(SHARED / "experiments-acoustic.csv"), "h_micrometre", "V_j_metre_per_second").T      # film thickness in micrometres, V_j in m/s
R_H = np.abs(H - H_C) / H_C


def inertial(alpha, r_h):
    """V_j in m/s for C_M = 1."""
    return V_C * r_h ** ((alpha - 1) / alpha)


def prefactor(alpha):
    """C_M by least squares in ln V_j over the measured points."""
    return np.exp(np.mean(np.log(V / inertial(alpha, R_H))))
