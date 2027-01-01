"""Compares the numbers in the drawings: every vertex of every line, symbol and filled area in output/ against manuscript/, both ways. Needs pdftocairo and pdftotext (Poppler).

Usage: python compare_points.py [fig04 figA1 ...]          no name: all. Writes output/points.csv.
far: vertices with no vertex of the other drawing within 0.01 pt (0.0035 mm on paper). worst: largest such distance in pt. words: words that are in one drawing only.
seen: vertices inside the frame of their panel and not of a white area; off: those of them, of both drawings, with no partner within 0.02 pt; rest: the largest distance of all others, in pt.
In Fig. 2 a contour or an interface that leaves its frame or meets a label is cut at another place; worst is the length of such a piece.
"""
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
NEAR = .01
NUMBER = re.compile(r"-?\d*\.?\d+(?:e-?\d+)?")


def run(*command):
    return subprocess.run(command, capture_output=True, check=True, stdin=subprocess.DEVNULL).stdout


def vertices(path):
    """Points of all paths, in pt, and whether each is seen and not the corner of a white box; letters (glyphs) are left out."""
    root, out, data = ET.fromstring(run("pdftocairo", "-svg", str(path), "-")), [], []
    named = {"#" + n.get("id"): n for n in root.iter() if n.get("id")}

    def corners(name, outer):
        """Smallest and largest x and y of a clipping path."""
        xy = []
        for p in named[name]:
            if p.tag.endswith("path"):
                xy.append(np.array(NUMBER.findall(p.get("d")), float).reshape(-1, 2))
            elif p.tag.endswith("rect"):
                x, y, w, h = (float(p.get(k, 0)) for k in ("x", "y", "width", "height"))
                xy.append([[x, y], [x + w, y + h]])
        xy = np.vstack(xy)
        xy = (np.c_[xy, np.ones(len(xy))] @ outer.T)[:, :2]
        return xy.min(0), xy.max(0)

    def walk(node, outer, seen=(np.full(2, -np.inf), np.full(2, np.inf))):
        for child in node:
            kind = child.tag.split("}")[1]
            if kind in ("defs", "clipPath", "mask"):
                continue
            m = child.get("transform")
            a, b, c, d, e, f = map(float, NUMBER.findall(m)) if m else (1, 0, 0, 1, 0, 0)
            here = outer @ np.array([[a, c, e], [b, d, f], [0, 0, 1]])
            low, high = seen
            if clip := child.get("clip-path"):
                a, b = corners(clip[4:-1], here)
                low, high = np.maximum(low, a), np.minimum(high, b)
            if kind == "path":
                xy = np.array(NUMBER.findall(child.get("d")), float).reshape(-1, 2)
                xy = (np.c_[xy, np.ones(len(xy))] @ here.T)[:, :2]
                white = child.get("fill", "").startswith("rgb(100%, 100%, 100%)") and child.get("stroke") is None
                out.append(xy)
                data.append(((xy >= low) & (xy <= high)).all(1) & (not white))
            elif kind == "use":
                name = child.get("{http://www.w3.org/1999/xlink}href")
                if "glyph" not in name:
                    walk([named[name]], here, (low, high))
            walk(child, here, (low, high))
    walk(root, np.eye(3))
    return np.vstack(out), np.concatenate(data)


def words(path):
    return Counter(run("pdftotext", str(path), "-").decode().split())


lines = ["file,vertices,vertices_manuscript,far,far_manuscript,worst_pt,seen,off,rest_pt,words"]
for theirs in sorted((ROOT / "manuscript").glob("*.pdf")):
    ours = ROOT / "output" / theirs.name
    if sys.argv[1:] and not theirs.name.startswith(tuple(sys.argv[1:])):
        continue
    if not ours.exists():
        lines.append(f"{theirs.name},missing,,,,,,,,")
        continue
    (a, in_a), (b, in_b) = vertices(ours), vertices(theirs)
    ab, ba = cKDTree(b).query(a)[0], cKDTree(a).query(b)[0]
    w, v, seen = words(ours), words(theirs), np.r_[ab[in_a], ba[in_b]]
    lines.append(f"{theirs.name},{len(a)},{len(b)},{(ab > NEAR).sum()},{(ba > NEAR).sum()},{max(ab.max(), ba.max()):.3f},{len(seen)},{(seen > 2 * NEAR).sum()},{seen[seen <= 2 * NEAR].max():.3f},{' '.join(((w - v) + (v - w)).elements())}")
(ROOT / "output" / "points.csv").write_text("\n".join(lines) + "\n")
print("\n".join(line.replace(",", "  ") for line in lines))
