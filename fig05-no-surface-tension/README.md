# Fig. 5

Jets with gas at Oh 0.030 whose surface tension was changed at the cut of the neck: (a) interfaces, (b) Re_j^2 against La_j, (c) squared speed ratio against sigma/sigma_0.

**Data.** `data/interfaces.csv`; `shared/surface-tension/with-gas/`, one file per jet, listed in `data/runs.csv`. The rows with `valid` = 0 lie too close to the cut and are not drawn. Drawn by `common/tension_figure.py`, as Fig. D2.

**Runs.** Recipe D of `runs/README.md`: one collapse with 20 cells, the neck cut at 4.92e-4 (the key says 5e-4), 14 values of sigma. Two more jets, with sigma_0 and with zero, are cut at 1.83e-4.

**From run to data.** `reduction/tension_set.py`, one command for all files.

**To know**

- The jet with zero surface tension was stopped by decision just after r_j = 0.03, at 0.0301. The others go on to 0.035. Its row at r_j = 0.03 lies between the two steps round it.
- In (a), both interfaces at r_j = 0.001 are those stored next to it, at r_j = 0.00102 (with sigma_0) and 0.00101 (zero). The others are within 0.1 % of their r_j.
