# Figures of the paper on singular Worthington jets

Redraws Figs. 1 to 17 and Table 1 from processed data, with one command. No solver is needed.
The manuscript is in the repository `VatsalSy/self-similar-worthington-jets-jfm`, the solvers are in [bursting-bubble-hybrid](https://github.com/comphy-lab/bursting-bubble-hybrid).

```bash
make figures          # all figures and Table 1, into output/ (make -j4 figures: four at a time, about 15 s)
make figure05         # one figure
make compare          # output/ against the figures of the manuscript, at 200 dpi
make check            # records.csv and pins.lock; reports, never blocks
```

Needed: [uv](https://docs.astral.sh/uv/) (installs the locked Python packages), TeX Live with `newtx`, first in `PATH`, Ghostscript, and for `make compare` Poppler (`pdftoppm`).

## Folders

| Folder | Figure |
|---|---|
| `fig01-schematic` | 1, schematic and nu(beta) |
| `fig02-phenomenology` | 2, bursting at three Oh |
| `fig03-collapse` | 3, interfaces before and after closure |
| `fig04-exponents` | 4, We_j and Q_j, exponents |
| `fig05-no-surface-tension` | 5, surface tension changed at the cut |
| `fig06-regularization` | 6, maximum of We_j |
| `fig07-experiments` | 7, comparison with experiments |
| `fig08-two-rescalings` | 8, two rescalings |
| `fig09-cone-fit` | 9, how the cone is measured |
| `fig10-local-slope` | 10, local slope of We_j |
| `fig11-wall-flow` | 11, flow at the wall |
| `fig12-sensitivity` | 12, mesh and cut |
| `fig13-gas-ratios` | 13, gas-to-liquid ratios |
| `fig14-ideal-jet` | 14, jet without gas |
| `fig15-ideal-jet-sigma` | 15, the same, surface tension changed at the cut |
| `fig16-gas-no-gas` | 16, gas against no gas |
| `fig17-acoustic-fits` | 17, fits to the acoustic experiments |
| `table1-cone-angle` | Table 1 |

Each holds `plot.py` (or `table.py`), `data/` where it has data of its own, and a README with the runs behind it. `shared/` has the data that several figures use, `common/` the code, `manuscript/` the figures and the table to compare with.

## From the runs to the figures

- `records.csv`: the run behind every drawn curve, with code, version, cut and cells, and whether this is recorded, inferred or not recorded.
- `pins.lock`: the version of every solver and dependency. `make check` compares it with the repositories: a mismatch is an error in the table, a source that cannot be reached is listed apart.
- `runs/`: the recipes and the parameters of the runs.
- `reduction/`: the scripts from the output of a run to the plotted data, and a list of those that are missing.

A reader can draw every figure. To repeat the runs is possible in part. Those with Basilisk C alone can be repeated where the driver is in a repository, though not bit by bit, since it is not recorded which release of Basilisk was installed (the scripts name v2026-01-13). Some drivers are known by their sha256 only and are in no repository yet. The finite-element part of the hybrid jets and all jets without gas also need the public library [singular-jets-gravity](https://github.com/comphy-lab/singular-jets-gravity). `runs/README.md` says which runs can be repeated.

Units: lengths in bubble radii R, speeds in (sigma/(rho R))^(1/2), times in (rho R^3/sigma)^(1/2). tau is the time from closure of the neck, or from the cut where a file says so. Oh is the Ohnesorge number, r_j the radius of the jet base, v_j the mean speed through it, We_j = v_j^2 r_j, Re_j = v_j r_j/Oh, Q_j = pi r_j^2 v_j, beta the semiangle of the cone, r_m the r_j at which We_j is largest.

## Placeholders

Figs. 4, 12 and 13 hold a few grey, open or dashed marks where a run is still to come. `SHOW` in `common/placeholders.py` turns them all on or off. To replace one, only the data change:

- Fig. 4(c): fill the empty values in `fig04-exponents/data/fitted-exponents.csv`.
- Fig. 12: add the rows of the new jet to `fig12-sensitivity/data/we.csv` and `radius.csv`. The columns `cells` (20, 15, 10) and `r_m_over_cut` (16, 5, 2) say which curve it is.
- Fig. 13: fill the empty `Re_m` in `fig13-gas-ratios/data/re-m.csv`.

Then add the run to `records.csv`, draw the figure again and copy it to `manuscript/`.

## Known differences from the manuscript

`make compare` lists them. The lines and symbols have the same coordinates. The equals sign is a little wider in current versions of the `newtx` fonts than in the figures of the manuscript, which moves some words by up to 0.6 mm. Fig. 2 is put together from separate frames, so that its edges and shading differ at the level of a pixel. In Fig. 12 the jets with 10 cells and the cuts r_m/5 and r_m/2 have more rows than in the manuscript.

## Licences

Code: GPL-3.0 (`LICENSE`). Data: see `LICENSE-DATA.md`.
