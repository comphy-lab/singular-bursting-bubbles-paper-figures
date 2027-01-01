# Fig. B1

Hybrid jets at Oh 0.030 for three meshes of the collapse and three cuts of the neck: (a) r_j against time from closure, (b) We_j against r_j.

**Data.** `data/we.csv`, `data/radius.csv`: nine jets, all to r_j = 1.

**Runs.** Recipe C of `runs/README.md`, with 20, 15 and 10 cells and cuts of 6e-5 (r_m/16), 1.83e-4 (r_m/5) and 4.92e-4 (r_m/2).

**From run to data.** `reduction/jet_rows.py`; as run, with the time of closure: `reduction/as-run/hybrid-jets/rows_to1.py`, `rows_new.py`, `tau.py`.
