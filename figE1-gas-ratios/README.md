# Fig. E1

Re_j at the maximum of We_j against the gas-to-liquid ratios of viscosity and density.

**Data.** `data/re-m.csv`. An empty `Re_m` is a run still to come, nine at present, drawn as a placeholder.

**Runs.** Standard gas: hybrid jets of Fig. 6, recipe C of `runs/README.md`; which cut gave each value is not recorded. No gas: recipe E, cuts 5e-5 and 1.5e-5.

**From run to data.** The row of `reduction/jet_rows.py` with the largest We_j, then Re_j = (We_j r_j)^(1/2)/Oh.
