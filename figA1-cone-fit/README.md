# Fig. A1

How the cone and its exponent are measured at Oh 0.030: (a) lines fitted to the wall, (b) semiangle in time, (c) exponents fitted over intervals.

**Data.** `shared/walls/`: whole interface, interface near the axis, outer line, angle in time. For (c) `shared/hybrid-jets/oh0.030.csv` and `shared/basilisk-jets-oh0.030.csv`.

**Runs.** (a,b) The collapse with 20 cells from which the hybrid jet of Fig. 4 leaves, recipe C of `runs/README.md`. (c) That jet, and three runs of Basilisk C with 5 cells: a, level 18; b, level 16; c, level 17.

**From run to data.** `reduction/as-run/cone-and-wall/walls.py`, then `rows.py`, with the fit of `common/cone.py`; `reduction/fit_exponents.py` for the exponents. The rows of Basilisk C: `reduction/as-run/basilisk-jet-base`.
