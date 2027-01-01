# How the runs were made

`records.csv` names the run behind every drawn curve, `pins.lock` the versions. This page gives the recipes the figure folders refer to. Nothing here is needed to draw the figures. Running the simulations needs computing resources: the main README says how much.

**Tried:** every program builds; the state at t = 0 comes out equal; the first steps of a first stage, a second stage, necks and jets with and without gas agree with ours. **Not tried:** any run to its end, the chain from one stage to the next as a whole, and the jets with gas and changed surface tension of recipe D.

Units: lengths in bubble radii R, speeds in (sigma/(rho R))^(1/2), times in (rho R^3/sigma)^(1/2). No gravity. The gas has 1e-3 of the density and 0.02 of the viscosity of the liquid. "Cells" are cells of Basilisk C per radius of curvature of the interface; "level" L means a smallest cell of 10/2^L.

## Where everything is

| Runs | Source | Parameters and options of each run |
|---|---|---|
| A. Basilisk C alone, from t = 0 | [Bursting-Bubble](https://github.com/comphy-lab/Bursting-Bubble), `papers/basilisk-drivers` | `params/` there; the table in its README has every run |
| A. carried on at level 12 or 13 | the same folder, `continued-1`, `continued-2` | the same |
| B. Basilisk C from a neck of 0.023 | [bursting-bubble-hybrid](https://github.com/comphy-lab/bursting-bubble-hybrid), tag `basilisk-approach-v2` | `runs/collapses/*-L16`, `*-L17` there |
| C, D. Jets with gas | the same, tag or commit of each run in `records.csv` | `runs/collapses/`, `runs/commands.csv` there |
| E. Jets without gas | the same, tags `gasfree-*` | `runs/commands.csv` there, names `nogas-*` |

Every run can be made from t = 0 with these sources. Our saved states and output are not public, and no step needs them.

**Start states.** At t = 0 all runs with gas have the same shape, `Bo0.0000.dat`, which lies beside the drivers; a serial run turns it into the first state (step 1 in the README of the hybrid repository; in recipe A the program does it itself). Each later stage starts from a state that the stage before it stores. Take the one whose time, neck radius or r_j is named in `records.csv`, or in `runs/collapses.csv` and `runs/commands.csv` of the hybrid repository. Your time of closure differs a little from ours, and the numbers in names such as `final_0001.dump` depend on when a run was stopped. So go by the neck radius before closure and by r_j after it: `tools/state.py` of the hybrid repository prints the stored state nearest to one.

## A. Basilisk C alone

Five versions of one driver, axisymmetric, with the parameter files in `params/`. The README in `papers/basilisk-drivers` says which driver and which header each run had, and gives the commands. Basilisk v2026-07-20 and GCC 13.3.0, proved for all of them. They started at t = 0 in one process with OpenMP, 24 to 96 threads, without MPI. Three runs were restarted once from a saved state, see `records.csv`. The saved states are written every `tsnap`, more often near the closure of the neck.

**Carried on at level 12 or 13.** For the late frames of Fig. 2 and the largest r_j of Fig. 4. The run starts from a saved state of a run of A, at the r_j given in the README of `papers/basilisk-drivers`, with the whole command (at Oh 0.025 to 0.035 at tau = 0.008). The finest level then falls by one per step to 12 or 13 and stays there (`drillRelaxLevel`). The program is `driver-4.c` with other output and safety stops, and with one change in the solution: the number of sweeps that the viscous solver carries from one step to the next is at most 8. It ran with MPI on 8 processes, in jobs that went on from the last saved state.

**One frame near closure, repeated.** For Fig. 3, and for Fig. 2 at Oh 0.030, a short stretch was run again from a saved state; the commands are in the same README under ["Frames near closure"](https://github.com/comphy-lab/Bursting-Bubble/tree/main/papers/basilisk-drivers#frames-near-closure-repeated-from-a-saved-state).

## B. Basilisk C from a neck of 0.023 to a small jet

Tag `basilisk-approach-v2`, from a saved state of a run of A with a neck radius near 0.023 (0.026 at Oh 0.045, 0.027 at Oh 0.030): 40 cells per neck radius, finest level 17 (16 at Oh 0.045). `tools/collapse.py NAME` of the hybrid repository prints the commands, for example for `0.030-5-L17`.

## C. Hybrid jet

The README of the hybrid repository gives every command, its `runs/` the input of every collapse and the options of every neck and jet. Two tools there do the joins: `tools/collapse.py 0.030-20` prints the commands of a collapse, leg by leg, with the time or neck radius at which to stop;
`tools/rerun.py jet-0.03-20-6e-05 --start FOLDER --out FOLDER` runs all parts of a jet and picks each start by radius. In short:

1. Collapse from t = 0, tag `basilisk-first-stage-v2`, `drillNcellsK` = cells. The finest level is raised at set times.
2. Tag `basilisk-approach-v2`, from a neck of 0.023 to one of 0.0144.
3. The state at r_n = 0.0144 becomes a finite-element state, which follows the neck down to the cut. Oh 0.020 to 0.0425: tag `hybrid-397d214`.

        run_handover.py STATE --pocket none --before RADII --gas 1 --oh OH --gas-viscosity OH/0.03

4. The neck is cut and the jet followed.

        run_handover.py NECK.npz --fem-state --cut CUT --pocket full --cut-extend --gas 1 --oh OH --gas-viscosity OH/0.03 --r-j-end END

   Longer jets are carried on with `--resume`. The jet with 20 cells and cut r_m/2 was carried on with the branch `main` (commit 5a67a08).

At Oh 0.045 step 3 starts from a saved state of a run of A at r_n = 0.0144, with the tags `hybrid-746290b` and `hybrid-25058b9`. At Oh 0.050 steps 1 and 2 are replaced by recipe B from the run of A, and a gas thread without a neck is cut (`--pocket none --cut-thread`), tag `hybrid-fdf99c5`.

## D. Jet with gas, surface tension changed at the cut

Oh 0.030. All jets start from one collapse, `0.030-20`, and its necks: recipe C, steps 1 to 3. The neck is cut at 4.92e-4, for 14 surface tensions, and at 1.83e-4, for sigma_0 and zero. The program is the branch `main` at commit 5a67a08. S is the surface tension over that before the cut; `--land` stores the surface at these r_j.

S above 1, in one run:

    run_handover.py neck-r0.000492.npz --fem-state --cut 4.92e-4 --pocket full --cut-extend --gas 1 --oh 0.03 --sigma S --r-j-end 0.0348 --land 5e-4,.001,.002,.003,.005,.01,.02,.03

S below 1, in two:

    run_handover.py neck-r0.000492.npz --fem-state --cut 4.92e-4 --pocket full --cut-extend --gas 1 --oh 0.03 --sigma S --r-j-end 0.00101 --land 5e-4,.001
    run_handover.py neck-r0.000492.npz ... --sigma S --pocket-step-sigma S --r-j-end 0.0348 --land .002,.003,.005,.01,.02,.03 --resume STATE

STATE is the last state of the first run. `--pocket-step-sigma` lets the time step follow S at the neck of the gas pocket. S = 1 is the jet of recipe C: tag `hybrid-397d214` to r_j = 0.0014, then the same commit of `main`; at the smaller cut the tag throughout.

With `tools/rerun.py` of the hybrid repository each jet is one command, for example

    python tools/rerun.py jet-0.03-20-0.000492-sigma0.5 --start NECK_FOLDER --out FOLDER

The jet with S = 0 at the larger cut need only reach r_j = 0.03; we stopped ours just after that. The README in `runs/` of the hybrid repository has the names of all the jets, the sha256 of our start states, what is recorded, and what to do if the jet with S = 0.125 stops early.

## E. Jet without gas

Oh 0.030, finite elements from t = 0, free surface at zero pressure.

1. Tag `gasfree-collapse`:

        run_bursting.py cases/bursting_oh0p03.json --out collapse --t-end 0.8 --t-post-end 0.02 --r-cut 5e-4 --elements-per-scale 18 --h-interface 0.012 --h-floor 1.4e-5

2. Neck, cut and jet, from the stored state of 1 at t = 0.4527 (`state_0009`):

        run_bursting.py cases/bursting_oh0p03.json --out jet --restart-from collapse/states/state_0009.dump --t-end 0.8 --t-post-end 1.0 --r-j-end END --r-cut CUT --h-floor FLOOR --elements-per-scale 18 --h-interface 0.012 --h-floor-start 1.4e-5 --pocket-corner join --corner-ratio 4 --corner-trim 1.0 --pocket-end absorb --recut --floor-neck-fraction 0.1667 --post-scale local --post-scale-floor 0.125 --snapshot-rn-decades 0.05

   | CUT | FLOOR | END | Tag |
   |---|---|---|---|
   | 5e-4 | 3.472e-6 | 0.3 | `gasfree-closing-v2` |
   | 1.5e-4 | 1.042e-6 | 0.3 | `gasfree-closing-v4`, with `--post-pits` |
   | 5e-5 | 3.472e-7 | 0.05 | the same |
   | 1.5e-5 | 1.042e-7 | 0.05 | the same |

3. Surface tension changed: tags `gasfree-tension-v1` to `-v3`, the command of 2 with `--sigma S`, from the state stored just after the cut at 5e-4 (`postcut_0001`).

With `tools/rerun.py` of the hybrid repository the same is

    python tools/rerun.py nogas-collapse --out collapse
    python tools/rerun.py nogas-neck --start collapse --out jet                 # cut 5e-4; the others are nogas-jet-1.5e-4, -5e-5, -1.5e-5
    python tools/rerun.py nogas-sigma4 --start jet --out sigma4

## From run to plotted data

The scripts are in `reduction/`; its README says which data each one makes and what was chosen by hand.

`tools/rerun.py` in the hybrid repository starts any finite-element run of `records.csv` with its version and options; you give it the folder of the run before.
