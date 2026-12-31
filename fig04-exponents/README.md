# Fig. 4

(a) We_j and (b) Q_j against r_j. (c) Exponents, fitted and predicted, against Oh.

**Data.** Lines: `shared/hybrid-jets/oh*.csv`. Symbols: `data/basilisk-symbols.csv`; `segment` separates the runs. (c): `data/fitted-exponents.csv` and `shared/cone-angles.csv`.

**Runs.** Lines: hybrid jets, 20 cells, recipe C of `runs/README.md`, cuts 1.55e-4, 1.83e-4, 6e-5 and 6e-5 at Oh 0.025, 0.030, 0.035 and 0.040. Symbols: Basilisk C, recipe B at the smallest r_j, recipe A beyond.

**From run to data.** `reduction/jet_rows.py` (lines), `reduction/fit_exponents.py` and `reduction/fit_cone.py` (c). An exponent is the median over all intervals of r_j <= 0.025 that span a factor of two or more; the bar goes from the smallest to the largest.

**Not recorded, missing or to come**

- The code of the runs carried on at level 12 or 13: six segments at the largest r_j.
- The script that chose the symbols of (a,b).
- The exponents at Oh 0.020, 0.027 and 0.045 were fitted to every stored row of these jets. From the thinned rows in `shared/hybrid-jets/by-cut.csv`, `fit_exponents.py` gives 0.6389, 0.6213 and 0.6183; drawn are 0.6340, 0.6210 and 0.6190.
- The hybrid jet at Oh 0.028 is a placeholder.
