# Fig. 15

As Fig. 5, for jets without gas.

**Data.** `data/interfaces.csv`; `shared/surface-tension/without-gas/`, listed in `data/runs.csv`. Drawn by `common/tension_figure.py`.

**Runs.** Recipe E of `runs/README.md`, cut 5e-4, 14 values of sigma from one state just after the cut.

**From run to data.** `reduction/jet_rows.py` for r_j, v_j, tau. The script behind the interfaces of (a) is missing.

**Inferred.** The file of the interfaces names no run; they are taken to be those of the jets in (b). For seven jets the code version follows from an option in their command.
