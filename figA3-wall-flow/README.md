# Fig. A3

(a) Interface, streamlines and cone at closure in the first stored frame with a jet. (b) Angle between the liquid velocity and the normal to the interface against r/r_j.

**Data.** `data/streamlines.csv`, `angle-hybrid.csv`, `angle-basilisk.csv`; `shared/walls/`.

**Runs.** Oh 0.025, 0.030 and 0.035. (a) and lines of (b): the hybrid jets of Fig. 4, recipe C of `runs/README.md`. Symbols of (b): Basilisk C, recipe A.

**From run to data.** `reduction/as-run/cone-and-wall/flow.py`, then `write5.py`: streamlines every 0.0075 along the wall, and the angle on the wall itself, from a stored finite-element field. `reduction/wall_angle.py` for Basilisk C: the velocity at the wall comes from a straight line through its values 1.5, 2.5 and 4 cells inside the liquid.
