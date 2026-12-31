# Fig. 9

How the cone and its exponent are measured at Oh 0.030: (a) lines fitted to the wall, (b) semiangle in time, (c) exponents fitted over intervals.

**Data.** `data/cavity.csv`, `outer-cone.csv`, `cone-angle-in-time.csv`; for (c) `shared/hybrid-jets/oh0.030.csv` and `shared/basilisk-jets-oh0.030.csv`.

**Runs.** (a,b) Basilisk C, 5 cells, level 18, recipe A of `runs/README.md`. (c) The hybrid jet of Fig. 4, recipe C, and three jets of Basilisk C with 5 cells: a, level 18; b, level 16; c, level 17.

**From run to data.** `reduction/fit_cone.py` for the angles, `reduction/fit_exponents.py` for the exponents. Missing: the script that rebuilt the jet base from the saved interfaces.
