# Table 1

Semiangle of the cone near the axis and the exponent that follows from it, for each Oh.

**Data.** `data/cone-fits.csv`: angle in single frames over three ranges of r. `table.py` interpolates in time and writes `output/table1-cone-angle.csv`.

**Runs.** Basilisk C, recipe A of `runs/README.md`; the run at each Oh is in `records.csv`.

**From run to data.** `reduction/fit_cone.py`, from the interface segments of each frame.
