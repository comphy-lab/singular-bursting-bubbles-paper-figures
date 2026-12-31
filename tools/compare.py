"""Compares output/ with the figures and the table of the manuscript, page by page at 200 dpi. Needs pdftoppm (Poppler). Writes output/comparison.csv.

differ: pixels that differ at all, in per cent of the page. strongly: those that differ by more than 64 of 255 levels.
"""
import subprocess
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "output"


def picture(path):
    raw = subprocess.run(["pdftoppm", "-r", "200", "-singlefile", str(path)], capture_output=True, check=True, stdin=subprocess.DEVNULL).stdout
    _, size, _, data = raw.split(b"\n", 3)
    w, h = map(int, size.split())
    return np.frombuffer(data, np.uint8).reshape(h, w, 3).astype(int)


lines = ["file,result,differ_percent,strongly_percent"]
for theirs in sorted((ROOT / "manuscript").glob("*.*")):
    ours = OUTPUT / theirs.name
    if not ours.exists():
        lines.append(f"{theirs.name},missing,,")
    elif theirs.suffix == ".csv":
        lines.append(f"{theirs.name},{'identical' if ours.read_text() == theirs.read_text() else 'DIFFERENT'},,")
    elif theirs.suffix == ".pdf":
        a, b = picture(ours), picture(theirs)
        if a.shape != b.shape:
            lines.append(f"{theirs.name},DIFFERENT SIZE,,")
            continue
        d = abs(a - b).max(2)
        lines.append(f"{theirs.name},{'differs' if d.any() else 'identical'},{100 * (d > 0).mean():.2f},{100 * (d > 64).mean():.2f}")
(OUTPUT / "comparison.csv").write_text("\n".join(lines) + "\n")
print("\n".join(line.replace(",", "  ") for line in lines))
