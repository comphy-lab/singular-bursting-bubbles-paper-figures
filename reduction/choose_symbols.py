"""Chooses the open symbols of Fig. 4(a,b) from the rows of the Basilisk C runs: fig04-exponents/data/basilisk-symbols.csv.

Usage: python choose_symbols.py > symbols.csv

Input: data/basilisk-jet-rows.csv.gz, the rows of each run with at least 20 cells across r_j. In most runs one row is one saved surface. In the four runs carried on in RUNS it is one step.
Rule: at each Oh the runs follow one another in the order of RUNS; each starts where the one before it ends. Nine nodes per decade, even in ln r_j, shifted by a quarter of a step from one Oh to the next;
at each node the nearest row within half a step. Beyond r_j = 0.03 every second one is left out, and those on the frame of the figure.
The order of the runs and the r_j at which oh0.030-a gives way were set by hand. At Oh 0.040 and beyond r_j = 0.0054 the radii were chosen by hand too: BY_HAND takes every row listed there.
"""
import csv
import gzip
from itertools import groupby
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUNS = {
    "0.025": [("0.025-5-L17", 9), ("oh0.025-b", 9), ("continued-1/oh0.025-L12", 9)],                                       # name of the run, last r_j
    "0.030": [("0.030-5-L17", 9), ("oh0.030-d", 9), ("oh0.030-a", .086), ("continued-1/oh0.030-L13", 9), ("oh0.030-a", 9)],
    "0.035": [("0.035-10-L17", 9), ("oh0.035-a", 9), ("continued-1/oh0.035-L13", 9), ("continued-1/oh0.035-L12", 9)],
    "0.040": [("0.040-10-L17", 9)]}
BY_HAND = {"0.040": ["oh0.040-c", "oh0.040-a", "continued-2/oh0.040-L13", "continued-2/oh0.040-L12"]}
PER_DECADE, RIGHT, LOWEST, ALL_BELOW = 9, 1.3 / 1.05, .5 * 1.07, .03


def spaced(rows, shift):
    x = PER_DECADE * np.log10([float(r["r_j"]) for r in rows]) - shift
    nearest = [(k, int(abs(x - k).argmin())) for k in range(int(np.floor(x[0])), int(np.ceil(x[-1])) + 1)]
    return [rows[i] for k, i in nearest if abs(x[i] - k) <= .5]


def main():
    runs = {}
    with gzip.open(HERE / "data/basilisk-jet-rows.csv.gz", "rt", newline="") as handle:
        for r in csv.DictReader(handle):
            runs.setdefault((r["Oh"], r["run"]), []).append(r)
    number = lambda text: text.rstrip("0").rstrip(".") if "." in text else text
    print("Oh,segment,r_j,We_j,cells_across_r_j,level")
    for n, oh in enumerate(RUNS):
        joined, last = [], 0.
        for run, end in RUNS[oh]:
            joined += [r for r in sorted(runs[oh, run], key=lambda r: float(r["r_j"])) if last < float(r["r_j"]) <= end]
            last = float(joined[-1]["r_j"])
        rows = spaced(joined, n / 4) + [r for run in BY_HAND.get(oh, []) for r in runs[oh, run] if float(r["r_j"]) > last]
        rows = [r for r in rows if float(r["r_j"]) < RIGHT and float(r["We_j"]) > LOWEST]
        late = [r for r in rows if float(r["r_j"]) > ALL_BELOW]
        rows = [r for r in rows if float(r["r_j"]) <= ALL_BELOW] + late[n % 2::2]
        letter = {}
        for run, some in groupby(rows, key=lambda r: r["run"]):
            letter.setdefault(run, "abcdef"[len(letter)])
            for r in some:
                print(",".join([oh, letter[run], *(number(r[k]) for k in ("r_j", "We_j", "cells_across_r_j", "level"))]))


if __name__ == "__main__":
    main()
