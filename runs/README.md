# How the runs were made

`records.csv` names the run behind every drawn curve, `pins.lock` the versions. This page gives the recipes the figure folders refer to. Nothing here is needed to draw the figures.

Units: lengths in bubble radii R, speeds in (sigma/(rho R))^(1/2), times in (rho R^3/sigma)^(1/2). No gravity. The gas has 1e-3 of the density and 0.02 of the viscosity of the liquid. "Cells" are cells of Basilisk C per radius of curvature of the interface; "level" L means a smallest cell of 10/2^L.

## Which runs a reader can repeat

| Runs | Repeat? |
|---|---|
| Basilisk C, driver in Bursting-Bubble or under a tag of the hybrid repository | yes, but not bit by bit: the scripts name Basilisk v2026-01-13, but which copy was installed is not recorded, nor which version of the header `params.h` each run had |
| Basilisk C, driver known by its sha256 only | not from here: the file is kept with the raw output of the run and is in no repository |
| Basilisk C, carried on at level 12 or 13 | not from here: the program of the continued part is known by its sha256 and is in no repository |
| Hybrid jets and jets with changed surface tension | the Basilisk C part yes; the finite-element part needs two private libraries, named in `pins.lock` |
| Jets without gas | needs one of these libraries |

The hybrid repository is private at present. All raw output is outside this repository.

## A. Basilisk C alone

Driver `burstingBubble-drillResolution.c`, axisymmetric, with the parameters of `basilisk-cases.csv`. The saved states are written every `tsnap`, more often near the closure of the neck.

    qcc -O2 -Wall -disable-dimensions -fopenmp -I../../src-local burstingBubble-drillResolution.c -o run -lm
    OMP_NUM_THREADS=24 ./run case.params

This is the compile line of the runs, with GCC 13.3.0. They started at t = 0 in one process with OpenMP, 24 to 96 threads, without MPI. Of the header `params.h` the last version is kept; its parameters and defaults are those of commit 9534af4 of Bursting-Bubble (`pins.lock`). Three runs were restarted once from a saved state, see `records.csv`.

**Carried on at level 12 or 13.** For the late frames of Fig. 2 and the largest r_j of Fig. 4. The run starts from a saved state of a run of A, at Oh 0.025 to 0.035 at tau = 0.008. The finest level then falls by one per step to 12 or 13 and stays there (`drillRelaxLevel`). The program is the driver of the level 15 runs with other output and safety stops, and with one change in the solution: the number of sweeps that the viscous solver carries from one step to the next is at most 8. It ran with MPI on 8 processes, in jobs that went on from the last saved state.

## B. Basilisk C from a neck of 0.023 to a small jet

Tag `basilisk-approach`, from a saved state of a run of A with a neck radius near 0.023 (0.026 at Oh 0.045): 40 cells per neck radius, finest level 17 (16 at Oh 0.045).

## C. Hybrid jet

The README of the hybrid repository gives every command, and its `examples/` the parameters at Oh 0.025 and 20 cells. In short:

1. Collapse from t = 0, tag `basilisk-first-stage-v2`, `drillNcellsK` = cells. The finest level is raised at set times.
2. Tag `basilisk-approach`, from a neck of 0.023 to one of 0.0144.
3. The state at r_n = 0.0144 becomes a finite-element state, which follows the neck down to the cut. Oh 0.020 to 0.0425: tag `hybrid-397d214`.

        run_handover.py STATE --pocket none --before RADII --gas 1 --oh OH --gas-viscosity OH/0.03

4. The neck is cut and the jet followed.

        run_handover.py NECK.npz --fem-state --cut CUT --pocket full --cut-extend --gas 1 --oh OH --gas-viscosity OH/0.03 --r-j-end END

   Longer jets are carried on with `--resume`.

At Oh 0.045 step 3 starts from a saved state of a run of A at r_n = 0.0144, with the tags `hybrid-746290b` and `hybrid-25058b9`. At Oh 0.050 a gas thread without a neck is cut (`--pocket none --cut-thread`), tag `hybrid-fdf99c5`.

## D. Jet with gas, surface tension changed at the cut

Oh 0.030. Collapse: run of A with 5 cells and level 18. Its saved state with a neck of 0.0271 goes to the finite-element code (tag `hybrid-dd2ab10`, `--pocket none --before 5e-4`). From this one neck:

    run_handover.py neck-r0.000500.npz --fem-state --cut 5e-4 --pocket full --cut-extend --gas 1 --oh 0.03 --sigma S --r-j-end 0.0348 --land 5e-4,.001,.002,.003,.005,.01,.02,.03

S is the surface tension over that before the cut; `--land` stores the surface at these r_j. For the smaller cut, 1.5e-4, the neck is followed further with the tag `hybrid-2baef1b`. Which version made which jet: `records.csv`.

## E. Jet without gas

Oh 0.030, finite elements from t = 0, free surface at zero pressure.

1. Tag `gasfree-collapse`: `run_bursting.py cases/bursting_oh0p03.json --t-end 0.8 --r-cut 5e-4 --elements-per-scale 18 --h-interface 0.012 --h-floor 1.4e-5`
2. Tag `gasfree-closing-v2` (cut 5e-4) or `gasfree-closing-v4` (cuts 1.5e-4, 5e-5, 1.5e-5), from a stored state of 1:

        run_bursting.py cases/bursting_oh0p03.json --t-end 0.8 --t-post-end 1.0 --r-j-end END --r-cut CUT --h-floor CUT/144 --elements-per-scale 18 --h-interface 0.012 --h-floor-start 1.4e-5 --pocket-corner join --corner-ratio 4 --corner-trim 1.0 --pocket-end absorb --recut --floor-neck-fraction 0.1667 --post-scale local --post-scale-floor 0.125 --snapshot-rn-decades 0.05 --restart-from STATE.dump

   Version 4 also has `--post-pits`.
3. Surface tension changed: tags `gasfree-tension-v1` to `-v3`, the command of 2 with `--sigma S`, from the state stored just after the cut at 5e-4.

## From run to plotted data

The scripts are in `reduction/`; its README says which data each one makes and which scripts are missing.
