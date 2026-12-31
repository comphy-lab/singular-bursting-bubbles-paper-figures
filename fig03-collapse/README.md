# Fig. 3

The interface before and after closure at Oh 0.025, 0.030 and 0.035, as computed and over its own length, r_n or r_j.

**Data.** `interfaces-oh*.csv`: segments of the interface in each frame. `frames.csv`: time, length and height of the corner or the jet base.

**Runs.** Basilisk C, recipe A of `runs/README.md`: Oh 0.025 with 5 cells and level 15, 0.030 with 5 cells and level 17, 0.035 with 10 cells and level 15. At each Oh one frame at |tau| near 1e-4 comes from the same run repeated from a saved state.

**From run to data.** `output_facets()` of Basilisk C writes the segments of a saved state; the program that called it is missing. `reduction/measure_frames.py` measures corner and jet base.
