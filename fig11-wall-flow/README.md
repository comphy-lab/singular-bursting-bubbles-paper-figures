# Fig. 11

(a) Interface, streamlines and cone at closure in the first frame with a jet. (b) Angle between the liquid velocity and the normal to the interface against r/r_j.

**Data.** `data/streamlines.csv`, `angle-basilisk.csv`, `angle-hybrid.csv`; `shared/interfaces-after-closure.csv`, `shared/cone-angles.csv`.

**Runs.** Oh 0.025, 0.030 and 0.035. (a) and symbols of (b): Basilisk C, recipe A of `runs/README.md`. Lines of (b): hybrid jets, taken to be those of Fig. 4 (inferred; the file names no run).

**From run to data.** `reduction/wall_angle.py`: the velocity at the wall comes from a straight line through its values 1.5, 2.5 and 4 cells inside the liquid. Missing: the scripts for the streamlines, for the segments of (a) and for the angles of the hybrid jets.
