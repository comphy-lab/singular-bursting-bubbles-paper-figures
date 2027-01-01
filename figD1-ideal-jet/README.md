# Fig. D1

The jet without gas at Oh 0.030: interface, speed and streamlines, wide views and close-ups, and We_j with and without gas.

**Data.** `data/wide-*.npz` and `close-*.npz`, the fields of the frames; `data/we.csv`.

**Runs.** Recipe E of `runs/README.md`: cut 1.5e-5 for the frames, cuts 1.5e-5 and 1.5e-4 for We_j. The frame at r_j = 0.028 comes from the jet cut at 5e-4. With gas: the hybrid jet of Fig. 4, recipe C.

**From run to data.** `reduction/jet_rows.py` for We_j. Frames, as run: `reduction/as-run/fields`. They need the stored finite-element fields.
