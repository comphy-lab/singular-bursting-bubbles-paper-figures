# From run to plotted data

These scripts read the output of a run, which is not in this repository, except the last one. Each was tested against the plotted data.

| Script | Makes | Test |
|---|---|---|
| `jet_rows.py` | r_j, v_j, tau of a finite-element jet: `shared/surface-tension`, `shared/hybrid-jets`, We_j in Figs. 6, 12, 14 | zero tension with gas: same rows; the point at r_j = 0.03 of Fig. 5 with `--at` |
| `surface_at.py` | surfaces of Fig. 5(a) | three surfaces: every drawn node is there |
| `measure_frames.py` | corner and jet base: `length` and `z0` in `fig03-collapse/data/frames.csv` | Oh 0.030: all 16 frames equal |
| `fit_cone.py` | `table1-cone-angle/data/cone-fits.csv`, cone angles of Figs. 4, 9 and 11 | Oh 0.025: all rows equal |
| `wall_angle.py` | `fig11-wall-flow/data/angle-basilisk.csv` | Oh 0.025: all 89 rows equal to 1e-4 degrees |
| `dump.py` | field of one frame of Fig. 2, for `fig02-phenomenology/snapshot.py` | reader tested through `wall_angle.py`; the frames of Fig. 2 were not made again |
| `fit_exponents.py` | exponents of Fig. 4(c), from `shared/` | hybrid at Oh 0.025, 0.030, 0.035, 0.040 and Basilisk C at 0.030 equal |

`facets.py` holds what they share: walking along the interface, jet base, corner. Interface segments come from `output_facets()` of Basilisk C, one text file per saved state.

## Missing

- the program that wrote the interface segments from the saved states
- thinning of the rows in `shared/hybrid-jets` and of the surfaces in Figs. 5(a) and 15(a)
- the joined table of all jets of Fig. 6, and the choice of the symbols in Fig. 4(a,b)
- the jet base rebuilt from saved surfaces of Basilisk C, which gives We_j of its symbols
- streamlines of Fig. 11(a), and the angles of the hybrid jets in Fig. 11(b)
- the interfaces of Fig. 8, which were read back from an earlier version of the figure
- the frames of Fig. 14: their script exists, but needs the finite-element fields and is tied to them
- the fits of Fig. 4(c) at Oh 0.020, 0.027 and 0.045 to every stored row of these jets
