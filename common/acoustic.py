"""Jets of acoustically driven bubbles (Figs. 7 and 17): the measured points and the constants of the two laws."""
import numpy as np

from shared import SHARED, columns, rows

H_C, RHO, SIGMA, MU, ALPHA = 20., 1e3, .072, 1e-3, .654250895984802      # h_c in micrometres, the others in SI units
OH_C = MU / np.sqrt(RHO * SIGMA * H_C * 1e-6)
H, V = columns(rows(SHARED / "experiments-acoustic.csv"), "h_micrometre", "V_j_metre_per_second").T      # film thickness in micrometres, V_j in m/s
