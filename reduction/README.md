# From run to plotted data

These scripts read the output of a run that you made with the recipe in [`runs/`](../runs/README.md); the last one and `choose_symbols.py`, `rescale_interfaces.py` read rows stored here. Each was tested once on the output of our own runs, against the plotted data; that is the column "Test". The scripts that made the other data are in [`as-run`](as-run), as a record: they expect the folders of our runs.

| Script | Makes | Test |
|---|---|---|
| `jet_rows.py` | r_j, v_j, tau of a finite-element jet: `shared/surface-tension`, `shared/hybrid-jets`, We_j in Figs. 6, B1, D1 | jets with and without gas: same rows |
| `tension_set.py` | all of `shared/surface-tension/with-gas` and the surfaces of Fig. 5(a), in one command | all 17 files equal, byte for byte; see below |
| `surface_at.py` with `--near`, then `thin_surface.py` | surfaces of Fig. D2(a) | all 12 surfaces equal before nodes are left out. `thin_surface.py` keeps the same nodes if the surface is first rounded to five digits, as ours was; without that it keeps up to two more or fewer |
| `jet_base.py` | jet base of a saved state of Basilisk C: symbols of Figs. 4(a,b) and 6 | 20 symbols of Fig. 4 equal to 6e-4. The 25 symbols of the runs with level 17 were read by `as-run/basilisk-jet-base/jet_measure.py`, equal to 2.3e-4; `jet_base.py` gives 24 of them to 4.2e-3 |
| `choose_symbols.py` | open symbols of Fig. 4(a,b) from the rows of Basilisk C in `data/` | the stored file, all 77 symbols |
| `rescale_interfaces.py` | interfaces of Fig. C1 from those of Fig. 3 | every stored point to 1.5e-4 |
| `recompute.py` | compares every stored row of the finite-element jets with the output of the runs | 33 404 rows of 109 curves: r_j equal to 4.4e-4, We_j to 1e-4, tau to 2.3e-4, relative |
| `measure_frames.py` | corner and jet base: `length` and `z0` in `fig03-collapse/data/frames.csv` | Oh 0.030: all 16 frames equal |
| `fit_cone.py` | cone of an interface of Basilisk C; the fit itself, `common/cone.py`, is that of Table A1 | all rows of an earlier table at Oh 0.025 equal |
| `wall_angle.py` | `figA3-wall-flow/data/angle-basilisk.csv` | Oh 0.025: all 89 rows equal to 1e-4 degrees |
| `dump.py` | field of one frame of Fig. 2, for `fig02-phenomenology/snapshot.py` | all 27 frames drawn again: 24 equal in every pixel, 3 at the start up to 0.4 % of the pixels |
| `fit_exponents.py` | exponents of Fig. 4(c), from `shared/` | the hybrid points at eight Oh and Basilisk C at Oh 0.030 come back as drawn to three digits; only the range at Oh 0.028 is off by 0.003, as its rows are stored thinned |

`facets.py` holds what they share: walking along the interface, jet base, corner. Interface segments come from a saved state of Basilisk C with `as-run/segments/facets.c`, one text file per state.

**The jet with gas and no surface tension.** Our rows were read while this jet was still running, at r_j = 0.030047; it was stopped a little later, at 0.030081. `tension_set.py` reads it up to 0.0300474, and the two jets with unchanged surface tension up to the last row we used for Fig. 5 (0.034885 and 0.1008238), also if your runs go further.
Read to its end, it would give `sigma-0.csv` four more rows, and `rdot_j` would change in the rows from r_j = 0.0272 on. No figure uses `rdot_j`. The row at r_j = 0.03 lies between the two steps round it, straight in ln v_j over ln r_j; all other rows are steps of the runs.

## Chosen by hand

Every step from the output of a run to a plotted row has a script. One was written later: the program that made the angle of the hybrid jets in Fig. A3(b) was not kept, and `as-run/cone-and-wall/flow.py` gives this angle to 0.054 degrees. Digitised points and placeholders have none. Set by hand, and kept as lists:

- which Basilisk C run follows which in Fig. 4(a,b), and the radii of its symbols at Oh 0.040 beyond r_j = 0.0054 (`choose_symbols.py`)
- the frames of Figs. 2, 3, C1, D1(a), A1(a) and A3(a) (`data/frames.csv`, `as-run/fields/frames.json`, `as-run/cone-and-wall`)
