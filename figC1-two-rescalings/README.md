# Fig. C1

The interfaces at Oh 0.030 before and after closure, as computed, over |tau|^(2/3) and over |tau|^0.606.

**Data.** `data/interfaces.csv`, segments in the coordinates of each panel; `data/frames.csv`.

**Run.** Basilisk C, 5 cells, level 17, the run of Fig. 3; recipe A of `runs/README.md`.

**From run to data.** `reduction/measure_frames.py` for `frames.csv`. The segments were read back from the vector paths of an earlier version of this figure; the table behind that version is missing. `reduction/rescale_interfaces.py` makes them again from the interfaces of Fig. 3, which are those of the same run: every stored point is there to 1.5e-4, the rounding of the drawing.
