# Fig. 14

The jet without gas at Oh 0.030: (a) interface, speed and streamlines, (b) We_j with and without gas, (c) slope of (b).

**Data.** `data/wide-*.npz` and `close-*.npz`, the fields of the frames; `data/we.csv`.

**Runs.** Recipe E of `runs/README.md`: cut 1.5e-5 for the frames, cuts 1.5e-5 and 1.5e-4 for (b). The frame at r_j = 0.028 comes from the jet cut at 5e-4. With gas: the hybrid jet of Fig. 4, recipe C.

**From run to data.** `reduction/jet_rows.py` for (b). The script that sampled the frames is not here: it needs the finite-element code and its stored states.
