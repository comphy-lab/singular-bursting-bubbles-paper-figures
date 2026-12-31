# Fig. 12

Hybrid jets at Oh 0.030 for three meshes of the collapse and three cuts of the neck: (a) r_j against time from closure, (b) We_j against r_j.

**Data.** `data/we.csv`, `data/radius.csv`. A case without rows is a placeholder.

**Runs.** Recipe C of `runs/README.md`, with 20 and 10 cells and cuts of 6e-5 (r_m/16), 1.83e-4 (r_m/5) and 4.92e-4 (r_m/2). With 10 cells the jets with the cuts r_m/5 and r_m/2 are complete to r_j = 0.01; the one with r_m/16 ends at r_j = 0.0014. Still to come: 15 cells.

**From run to data.** `reduction/jet_rows.py`.

The figure in `manuscript/` was made before the last rows of the two complete jets with 10 cells, so `make compare` shows a difference.
