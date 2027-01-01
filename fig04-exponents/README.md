# Fig. 4

(a) We_j and (b) Q_j against r_j. (c) Exponents, fitted and predicted, against Oh.

**Data.** Lines: `shared/hybrid-jets/oh*.csv`. Symbols: `data/basilisk-symbols.csv`; `segment` separates the runs. (c): `data/fitted-exponents.csv` and `shared/walls/`, the cone of the collapse from which each hybrid jet leaves.

**Runs.** Lines: hybrid jets, 20 cells, recipe C of `runs/README.md`, cuts 1.55e-4, 1.83e-4, 6e-5 and 6e-5 at Oh 0.025, 0.030, 0.035 and 0.040. Symbols: Basilisk C, recipe B at the smallest r_j, recipe A beyond. Six segments at the largest r_j come from runs carried on at level 12 or 13, by the programs `continued-1` and `continued-2` in `papers/basilisk-drivers` of Bursting-Bubble.

**From run to data.** `reduction/jet_rows.py` (lines), `reduction/fit_exponents.py` and `reduction/fit_cone.py` (c); as run: `reduction/as-run/hybrid-jets`, `cone-and-wall` and, for the symbols, `basilisk-jet-base`. `reduction/choose_symbols.py` picks the symbols from the rows of the runs. An exponent is the median over all intervals of r_j <= 0.025 that span a factor of two or more; the bar goes from the smallest to the largest. The hybrid jets are fitted from r_j = 1.5e-3 r_m(Oh)/r_m(0.030) on. At Oh 0.045 the fit starts at r_j = 7.34e-3 instead, the first point of Basilisk C at this Oh; the rule would start at 9.5e-3 and give 0.615 (0.612 to 0.618) instead of 0.619 (0.611 to 0.629).

For the jets at Oh 0.020, 0.027 and 0.045 every stored row is in `shared/hybrid-jets/oh*-every-row.csv`. `fit_exponents.py` thins them to at most 40 rows per decade. It returns the median and range of all seven hybrid points as drawn, to three digits.

**Mesh of Basilisk C at Oh 0.020.** In the four runs behind this point of (c), "5", "20" and "40 cells" hold only until about 2e-3 before closure, when the driver counted the jet as formed while its base was still a ring of radius about 0.047, and the finest level fell from 13-15 to 11; at Oh 0.025 to 0.028 the level was held at 15, and from 0.030 on it follows the curvature.

**Oh 0.028.** The point in (c) is fitted to the rows this jet had on 1 January 2027 (`shared/hybrid-jets/oh0.028.csv`).
