# Fig. 5

Jets with gas at Oh 0.030 whose surface tension was changed at the cut of the neck: (a) interfaces, (b) Re_j^2 against La_j, (c) squared speed ratio against sigma/sigma_0.

**Data.** `data/interfaces.csv`; `shared/surface-tension/with-gas/`, one file per jet, listed in `data/runs.csv`. Drawn by `common/tension_figure.py`, as Fig. 15.

**Runs.** Recipe D of `runs/README.md`: one neck from one collapse, cut at 5e-4, 14 values of sigma. Two more jets, with sigma_0 and with zero, are cut at 1.5e-4.

**From run to data.** `reduction/jet_rows.py` for r_j, v_j, tau, with `--at` for a value at a given r_j; `reduction/surface_at.py` for the interfaces. The step that leaves out nodes on nearly straight lines is missing.

**The jet with zero surface tension**

- The rows up to r_j = 0.0121 come from the first run, which ended there for want of memory. A repeat gives the same rows.
- The point at r_j = 0.02 (v_j = 71.60) is a value of the repeat, from a fit to its rows round this r_j. Inferred: the source file names no run, the numbers agree.
- The point at r_j = 0.03 (v_j = 52.35) comes in the same way from a third run, without the capillary limit of the time step. The repeat, which has the limit, gives 52.39, 0.08 % more.
- In (a), the interfaces with zero surface tension at r_j = 0.02 and 0.03 come from the jet cut at 1.5e-4, those with sigma_0 beside them from the jet cut at 5e-4.
