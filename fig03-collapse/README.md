# Fig. 3

The interface before and after closure at Oh 0.025, 0.030 and 0.035, as computed and over its own length, r_n or r_j.

**Data.** `interfaces-oh*.csv`: segments of the interface in each frame. `frames.csv`: time, length and height of the corner or the jet base.

**Runs.** Basilisk C, recipe A of `runs/README.md`: Oh 0.025 with 5 cells and level 15, 0.030 with 5 cells and level 17, 0.035 with 10 cells and level 15. At each Oh one frame at |tau| near 1e-4 comes from the same run repeated from a saved state (`repeated/` in the records). Its commands are in the README of `papers/basilisk-drivers`, under ["Frames near closure"](https://github.com/comphy-lab/Bursting-Bubble/tree/main/papers/basilisk-drivers#frames-near-closure-repeated-from-a-saved-state).

**From run to data.** `reduction/as-run/segments/facets.c` writes the segments of a saved state: as they are before closure, and after it the line through their midpoints (`walk` in `reduction/facets.py`). `reduction/measure_frames.py` measures corner and jet base.
