"""One frame of Fig. 2 as a PDF: speed (blue), streamlines (grey) and interface (orange), mirrored about the axis.

Usage: python snapshot.py FIELD.npz wide|close OUTPUT.pdf
FIELD.npz holds a frame sampled on square pixels: z, r (centres), uz, ur (rows along z, not a number in the gas) and seg, the interface as segments of (z, r) ends.
These files (0.5 MB per frame) are not in this repository; the PDFs in snapshots/ are.
"""
import sys
from pathlib import Path

import numpy as np
from matplotlib import colormaps
from matplotlib.collections import LineCollection

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import style    # noqa: E402
from layout import BOX, HEIGHT, NORM, WIDTH    # noqa: E402

LINE, DENSITY = {"wide": .6, "close": .8}, {"wide": .38, "close": .42}


def draw(field, kind, target):
    d = np.load(field)
    z, r, uz, ur = d["z"], d["r"], d["uz"], d["ur"]
    z0, z1, _, r1 = BOX[kind]
    style.configure()
    fig = style.plt.figure(figsize=(WIDTH[kind] / 25.4, HEIGHT[kind] / 25.4))
    ax = fig.add_axes((0, 0, 1, 1))
    speed = np.hypot(uz, ur)
    ax.imshow(np.ma.masked_invalid(np.concatenate([speed[:, ::-1], speed], 1)), origin="lower", extent=(-r1, r1, z0, z1), cmap=colormaps["Blues"], norm=NORM[kind],
              interpolation="bilinear", zorder=0)
    for sign in (-1, 1):
        ax.streamplot((sign * r)[::sign][::2], z[::2], (sign * ur)[:, ::sign][::2, ::2], uz[:, ::sign][::2, ::2], color="#6F6F6F", density=DENSITY[kind], linewidth=style.LW_THIN,
                      arrowsize=.45, minlength=.12, maxlength=2., zorder=2)
        ax.add_collection(LineCollection(np.stack([sign * d["seg"][..., 1], d["seg"][..., 0]], -1), colors=style.INTERFACE, linewidths=LINE[kind], capstyle="round", zorder=4))
    ax.axvline(0, color="0.6", lw=style.LW_THIN, zorder=1)
    ax.set(xlim=(-r1, r1), ylim=(z0, z1), aspect="equal", xticks=[], yticks=[])
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.savefig(target, metadata={"CreationDate": None})


if __name__ == "__main__":
    draw(*sys.argv[1:])
