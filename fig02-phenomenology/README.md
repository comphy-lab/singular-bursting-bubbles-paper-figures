# Fig. 2

Bursting at Oh 0.025, 0.030 and 0.035: the whole cavity, and the passage through closure.

`plot.py` puts the frames of `snapshots/` together with `pdflatex`; `data/frames.csv` lists them. They are stored as drawn, because their fields are too large for this repository. With a field at hand, `snapshot.py` draws a frame again.

**Runs.** Basilisk C, recipe A of `runs/README.md`. Up to tau = 0.0054, Oh 0.025: 5 cells, level 15; Oh 0.030: 5 cells, level 17, and level 16 (second run) at tau = 0.0054; Oh 0.035: 10 cells, level 15. The frame at Oh 0.030 and tau = 1e-4 comes from the run repeated from a saved state. The frames at tau = 0.5 and 1 come from runs carried on from a saved state with a coarser finest level, 12 at Oh 0.025 and 0.035, 13 at Oh 0.030.

**From run to data.** `reduction/dump.py` gives the field of a saved state, `snapshot.py` its PDF.

The program of these continued runs is `papers/basilisk-drivers/continued-1` of Bursting-Bubble; the README there gives the start and the whole command, and that of the repeated frame.
