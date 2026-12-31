# Fig. 7

Largest jet velocity against film thickness h: the experiments of Cattaneo, Presse and Supponen, the inertial law and their inertio-capillary law, equation (6) of their paper, which has no fitted prefactor.

The inertial law is

    V_j = C_M (sigma/(rho h_c))^(1/2) r_h^((alpha-1)/alpha),   r_h = |h - h_c|/h_c,

with h_c = 20 micrometres, water (rho = 1000 kg/m^3, sigma = 0.072 N/m), alpha = 0.654 and C_M = 3.8. The fit to the 43 points gives C_M = 3.76 (Fig. 17).

**Data.** `shared/experiments-acoustic.csv`, digitised points. No runs. The inertial law is in `common/acoustic.py`, the inertio-capillary one in `plot.py`.
