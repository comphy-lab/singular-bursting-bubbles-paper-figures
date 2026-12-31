# Fig. 12

Hybrid jets at Oh 0.030 for three meshes of the collapse and three cuts of the neck: (a) r_j against time from closure, (b) We_j against r_j.

**Data.** `data/we.csv`, `data/radius.csv`. A case without rows is a placeholder.

**Runs.** Recipe C of `runs/README.md`, with 20 and 10 cells and cuts of 6e-5 (r_m/16), 1.83e-4 (r_m/5) and 4.92e-4 (r_m/2). Still to come: 15 cells, and the jet with 10 cells and the cut r_m/5 beyond r_j = 0.00165.

**From run to data.** `reduction/jet_rows.py`.

The jet with 10 cells and the cut r_m/2 now reaches r_j = 0.01. The figure in `manuscript/` was made before these last rows, so `make compare` shows a difference.
