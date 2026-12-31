# Fig. 8

The interfaces at Oh 0.030 before and after closure, as computed, over |tau|^(2/3) and over |tau|^0.607.

**Data.** `data/interfaces.csv`, segments in the coordinates of each panel; `data/frames.csv`.

**Run.** Basilisk C, 5 cells, level 17, the run of Fig. 3; recipe A of `runs/README.md`. The frame nearest to tau = 1e-4 is taken to be the repeated one of Fig. 3 (inferred).

**From run to data.** `reduction/measure_frames.py` for `frames.csv`. The segments were read back from the vector paths of an earlier version of this figure; the table behind that version is missing.
