# Fig. 2

Bursting at Oh 0.025, 0.030 and 0.035: the whole cavity, and the passage through closure.

`plot.py` puts the frames of `snapshots/` together with `pdflatex`; `data/frames.csv` lists them. They are stored as drawn, because their fields are too large for this repository. With a field at hand, `snapshot.py` draws a frame again.

**Runs.** Basilisk C, recipe A of `runs/README.md`. Oh 0.025: 5 cells, level 15. Oh 0.030: 5 cells, level 17 up to tau = 1e-4, and level 16 (second run) at tau = 0.0054. Oh 0.035: 10 cells, level 15.

**From run to data.** `reduction/dump.py` gives the field of a saved state, `snapshot.py` its PDF.

**Not recorded.** The code that carried the run at Oh 0.030 on at level 13, frames at tau = 0.5 and 1.
