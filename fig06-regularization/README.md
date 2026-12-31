# Fig. 6

(a) Re_j at the maximum of We_j and (b) the radius r_m of that maximum, against Oh. Insets: We_j of the hybrid jets.

**Data.** `shared/hybrid-jets/maxima.csv` and `by-cut.csv`; `data/half-rm-cuts.csv`, jets cut at r_m/2; `data/basilisk-maxima.csv`.

**Runs.** Hybrid jets, recipe C of `runs/README.md`; cells and cut of each are in the tables. Basilisk C alone: recipe B, at Oh 0.050 recipe A.

**From run to data.** `reduction/jet_rows.py` for each jet; the maximum is the stored row with the largest We_j. The script that joined and thinned the tables is missing.

**Inferred.** For most jets the code version is that of the whole set, tag `hybrid-397d214`, and was not read from the run itself. `records.csv` says which.
