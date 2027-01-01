# Fig. D2

As Fig. 5, for jets without gas.

**Data.** `data/interfaces.csv`; `shared/surface-tension/without-gas/`, listed in `data/runs.csv`. Drawn by `common/tension_figure.py`.

**Runs.** Recipe E of `runs/README.md`, cut 5e-4, 14 values of sigma from one state just after the cut.

**From run to data.** `reduction/jet_rows.py` for r_j, v_j, tau; `reduction/surface_at.py` with `--near` and then `reduction/thin_surface.py` for the interfaces. The rows as run: `reduction/as-run/surface-tension`.

The interfaces in (a) come from the two jets of (b) run again with the same settings, to store the surface at given times: `nogas-sigma1-surfaces`, `nogas-sigma0-surfaces` and, at r_j = 0.03, `nogas-sigma1-surface-0.03` in `runs/commands.csv` of the hybrid repository. The one with zero surface tension at r_j = 0.03 was stored by the jet of (b) itself.

**Inferred.** For seven jets of (b,c) and two of those for (a) the code version follows from an option in their command.
