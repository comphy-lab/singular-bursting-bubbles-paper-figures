# Reduction scripts as they were run

These are the scripts that made the stored rows from the output of the solvers, kept as a record of every step. They are not a program to install: each expects the folders in which the runs lay. Those folder names were replaced by words in capitals (`RUNS`, `RUNS_GASFREE`, `ARCHIVE`, `WORK_A`, `WORK_B`, `PAPER_FIGURES`; below `RUNS`, one word for each set of runs, such as `HYBRID_RUNS`, `OWN_CONE` or `JETS_TO_1`), and computer names by `machine1` to `machine3`. Two more changes: remarks in a few first lines (in `flow.py` how to start it), and cases that stand behind no figure, which were taken out of some lists. The rest is as it ran. `sources.csv` gives the sha256 of every script as it was run and the number of words replaced.

To use one on your own run, take the function you need and give it your folder. The scripts one folder up do this for the commonest steps and need no change. Figure numbers inside the scripts are those of the day, not those of the paper.

| Folder | What the scripts do | For |
|---|---|---|
| `segments` | `facets.c` writes the interface segments of a saved state of Basilisk C | 2, 3, 4, A1 to A3, C1 |
| `basilisk-jet-base` | `build_curves.py`, `build_fine.py`: rows of r_j and We_j from jet bases rebuilt from saved surfaces; `build_outer.py`: the same to r_j = 1; `build_basilisk_maxima.py`: maximum of We_j; `dump2cells.py`, then `jet_measure.py` with `geom.py`: jet bases of the runs with level 17 from saved states, listed in `runs.py`; `corner.py`, `neck.py`, `profiles.py`: neck and corner before closure | symbols of 4 and 6, 3, 7, A2 |
| `hybrid-jets` | `fig4data.py`: one jet per Oh, joined, and the rule for its first row; `exponents.py`: exponents; `rows.py`, `setrows.py`, `table.py`: thinned rows; `finaltable.py`, `setread.py`, `score537.py`, `halfread.py`, `kwin.py`, `conewall.py`: maximum of We_j for every cut; `rows_new.py`, `rows_to1.py`, `tau.py`, `closure.py`: the nine jets of B1 and their time of closure | 4, 6, 7, A2, B1, C1, Table B1 |
| `surface-tension` | `fig5_nogas.py`, `fig5_tables.py`, `fig5_runs.py`: rows of the jets without gas and with changed surface tension. The check that a text in `fig5_tables.py` names has been passed. The jets with gas: `tension_set.py`, one folder up | D2, D3, Table D1 |
| `cone-and-wall` | `walls.py`, then `rows.py`: cone angle in time and at closure; `one_collapse.py`: the same for one collapse; `flow.py`, then `write5.py`: streamlines and angles at the wall; `exponent_from_own_cone.py`: exponent at the three Oh without a symbol in 4(c) | 4(c), A1, A3, Table A1 |
| `fields` | `fem.py`: reader of a finite-element field and its stream function; `build.py`, `build19.py` with its list of frames `frames.json`, `pack19.py`: fields on a regular grid, rounded to 12 binary digits (stream function 16). We_j of these frames is v_j^2 r_j. The frame at r_j = 0.028 is the last but one of the jet cut at 5e-4, window `zoom` of `build.py` | D1, A3 |

**Thinning of the lines of Fig. 4.** No script was kept. The rule was found again from the rows and gives all 69 at each Oh: 45 radii even in ln r_j from the first row to the last below 0.03, then the radii 2 to 25 of 25 even from there to the last row; at each radius the nearest stored row. The stored rows of `shared/hybrid-jets` are the rows before this thinning where the file is called `every-row`.

**Names of runs.** Runs of Basilisk C have the names of `papers/basilisk-drivers/params` in Bursting-Bubble, for example `oh0.030-d`; the scripts ran with our own numbers.  Names of finite-element runs say what they are: `N025k20` is the neck at Oh 0.025 with 20 cells, `J025k20-cut0.000155` the jet after that cut, a last `R` the repeated collapse, `-t1`, `-s1`, `-f1` its later parts. With the surface tension changed, `B5-...` is a jet without gas.

**Files they read.** `import cone` is `common/cone.py`. `out/closure.csv`, which `rows.py` writes and `flow.py` and `write5.py` read, is `shared/walls/closure.csv`.

**Not here**, because they only draw or set folder names: `common.py`, `surface.py` and the readers of the older tables.
