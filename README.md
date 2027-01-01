# Figures of the paper on singular Worthington jets

Draws Figs. 1 to 7 and A1 to F1 and makes Tables A1, B1 and D1 from stored data, with one command. No solver is needed for that.

The solvers are in [bursting-bubble-hybrid](https://github.com/comphy-lab/bursting-bubble-hybrid) and [Bursting-Bubble](https://github.com/comphy-lab/Bursting-Bubble).

## What you can do with it

- **Draw every figure and table again** from the stored rows, on a laptop, in about a minute.
- **Run the simulations yourself** with the recipe: the code, its version, and the input and command of every run. The version is exact where it is recorded; where it is probable or inferred, the table below and `records.csv` say so. **You need computing resources for this** (see below).

The output of our runs and their saved states are not here. You make them with the recipe.

### 1. Draw the figures again

    make figure04         # one figure; the names are in the table below
    make tableA1          # one table
    make figures          # everything, into output/; make -j2 figures takes about a minute
    make points           # every drawn point of output/ against the figures of the paper
    make compare          # the same as pictures, at 200 dpi, and the tables

You need [uv](https://docs.astral.sh/uv/), which installs Python 3.13.17 (`uv python install 3.13.17`; the number is in `.python-version`) and the locked packages; TeX Live with `newtx`, first in `PATH` (the figures of the paper were set with TeX Live 2026); Ghostscript; and Poppler for the two comparisons.

**Tested.** All 17 figures and 3 tables were drawn from a clean clone. `make points` compares every corner of every line, symbol and filled area with the figures of the paper:

- Figs. 1, 4, 6, 7, A1, A2, A3, B1, C1, D1, D3, E1 and F1: no difference (0.000 pt).
- Figs. 3, 5 and D2: only the white boxes behind labels move, by up to 0.20 pt (0.07 mm). Everything else is equal to 0.004 pt.
- Fig. 2: of 989 706 visible points, 30 are off by more than 0.02 pt, at most 3.9 pt, all where a line is cut by a label or by the frame. The others are equal to 0.012 pt. The column `worst` also counts points outside the frame and shows 28 pt.
- Tables A1, B1 and D1: identical.

Letters can sit differently by a fraction of a point, so `make compare` reports "differs" for most figures.

### 2. Run the simulations: the recipe

[`runs/README.md`](runs/README.md) has the five recipes, A to E; the table below says which figure needs which. `records.csv` names the run behind every curve.

What it takes:

| Part | Computing |
|---|---|
| Basilisk C, collapse from t = 0 (recipes A to D) | hours to days on 24 to 96 cores for each run: a cluster or a large workstation |
| Finite elements, jet without gas (recipe E) | no Basilisk C. About three hours on two cores for the first jet |
| Finite elements, neck or jet with gas | one thread, 1 to 16 hours for most jets; the longest are carried on in several parts |

**Start states.** You make them yourself, and no stored file is needed. The bubble shape at t = 0 is in the repositories of the code; a short serial run turns it into the first state; each later stage starts from a state that the stage before it stores. `records.csv` and `runs/commands.csv` of the hybrid code say which one.

**Do not expect equal digits.** Sums over cells and the linear solver depend on the processor, the compiler and the number of threads.

### 3. From your runs to the plotted rows

The scripts in [`reduction/`](reduction/README.md) read the files that the recipe writes: `collapse.txt` and the stored surfaces of a finite-element run, the saved states of a Basilisk C run.

    python reduction/jet_rows.py FOLDER/collapse.txt > jet.csv      # r_j, v_j, tau of one jet
    python reduction/tension_set.py RUNS OUT                        # all rows and surfaces of Fig. 5
    python reduction/recompute.py RUNS                              # every jet in RUNS/NAME against the stored rows

Its README lists what each script makes. A few steps were done by hand; they are listed there too.

## Versions behind the plotted runs

| Code | Version |
|---|---|
| Basilisk C, from [comphy-lab/basilisk-C](https://github.com/comphy-lab/basilisk-C) | releases v2026-07-20 (all runs of recipe A from t = 0; hybrid collapses at Oh 0.030 with 15 cells and at Oh 0.028) and v2026-05-21 (the other hybrid collapses). Runs carried on at level 12 or 13: v2026-05-21, **probable**, not proved |
| [Bursting-Bubble](https://github.com/comphy-lab/Bursting-Bubble), drivers of recipe A | folder `papers/basilisk-drivers`, commit `9be29ea` |
| [bursting-bubble-hybrid](https://github.com/comphy-lab/bursting-bubble-hybrid) | one tag for every version that ran, named in `records.csv`; the jets with gas and changed surface tension (Figs. 5, D3) ran with `main` at commit `5a67a08`. Gas-free jets with surface tension 0.125, 0.1768, 0.3536, 0.7071, 1.414, 2.828 and 5.657, and two that stored the surfaces of Fig. D2(a): tag `gasfree-tension-v3`, **inferred**, not recorded. Recipes, inputs and commands at commit `0dca11a` |
| [pyoomph](https://github.com/comphy-lab/pyoomph) | 0.2.1, commit `f912ac1` |
| [singular-jets-gravity](https://github.com/comphy-lab/singular-jets-gravity), library of the finite-element code | commit `1b273dc` |

Full commit ids, the commit of every tag, sha256 of the drivers, compilers, flags and Python packages are in `pins.lock`. It also says what is recorded, what was proved by building the program again, and what is inferred.

## Which command for which figure

"Runs" is the recipe in `runs/README.md`; `records.csv` names the run behind every curve. "Reduction" makes the stored rows from the output of the runs; scripts in `as-run` are a record: put your folder names in them.

| Figure | Draw | Runs | Reduction |
|---|---|---|---|
| 1 schematic | `make figure01` | none | none |
| 2 bursting at three Oh | `make figure02` | A | `dump.py`, then `fig02-phenomenology/snapshot.py` |
| 3 collapse of the interfaces | `make figure03` | A | `as-run/segments/facets.c`, `measure_frames.py` |
| 4 We_j, Q_j, exponents | `make figure04` | C; symbols A, B | `jet_rows.py`, `fit_exponents.py`; symbols `jet_base.py`, `choose_symbols.py` |
| 5 surface tension changed at the cut | `make figure05` | D | `tension_set.py` |
| 6 maximum of We_j | `make figure06` | C; diamonds A, B | `jet_rows.py`, largest We_j; diamonds `jet_base.py` |
| 7 experiments | `make figure07` | none | digitised points |
| A1 how the cone is measured | `make figureA1` | C; (c) also A | `as-run/cone-and-wall`, `fit_exponents.py` |
| A2 local slope of We_j | `make figureA2` | C | `jet_rows.py` |
| A3 flow at the wall | `make figureA3` | C; symbols A | `as-run/cone-and-wall`, `wall_angle.py` |
| B1 mesh and cut | `make figureB1` | C | `jet_rows.py` |
| C1 two rescalings | `make figureC1` | A | as Fig. 3, then `rescale_interfaces.py` |
| D1 jet without gas | `make figureD1` | E; with gas C | `jet_rows.py`, `as-run/fields` |
| D2 the same, surface tension changed | `make figureD2` | E | `jet_rows.py`, `surface_at.py`, `thin_surface.py` |
| D3 gas against no gas | `make figureD3` | D, E | `tension_set.py`; without gas `jet_rows.py` |
| E1 gas-to-liquid ratios | `make figureE1` | C, E | `jet_rows.py`, largest We_j |
| F1 fits to the experiments | `make figureF1` | none | digitised points |
| Table A1 cone and exponents | `make tableA1` | C | as Figs. A1 and 4 |
| Table B1 change with the cut | `make tableB1` | C | as Fig. 6 |
| Table D1 speed of widening | `make tableD1` | E | `jet_rows.py` |

**What is still open.** Fig. E1 has nine placeholders, grey and marked as such, where a run is to come. To add a value, fill it in `figE1-gas-ratios/data/re-m.csv` and draw again.

## What is where

- `fig*-*`, `table*-*`: `plot.py` or `table.py`, `data/`, and a README with the runs behind it.
- `shared/`: data of several figures. `common/`: code of several figures. `manuscript/`: the figures and tables of the paper, to compare with.
- `records.csv`: the run behind every curve: code, version, cut, mesh, and what is recorded and what is inferred.
- `pins.lock`: the version of every solver and package, and how each is known. `make check` follows every record to its command, parameters, tag and start state in the two other repositories, and ends with an error if one link is broken.
- `runs/`: the recipes. `reduction/`: from output to stored rows, and what was chosen by hand.

The figures had other numbers until 31 December 2026:

| Before | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | Table 1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Now | C1 | A1 | A2 | A3 | B1 | E1 | D1 | D2 | D3 | F1 | Table A1 |

Units: lengths in bubble radii R, speeds in (sigma/(rho R))^(1/2), times in (rho R^3/sigma)^(1/2). tau is the time from closure of the neck, or from the cut where a file says so. Oh is the Ohnesorge number, r_j the radius of the jet base, v_j the mean speed through it, We_j = v_j^2 r_j, Re_j = v_j r_j/Oh, Q_j = pi r_j^2 v_j, beta the semiangle of the cone, r_m the r_j at which We_j is largest.

## Licences

Code: GPL-3.0 (`LICENSE`). Our data: CC BY 4.0. The digitised points from the literature and the PDFs in `manuscript/` keep their own terms. `LICENSE-DATA.md` says which file is under which licence.
