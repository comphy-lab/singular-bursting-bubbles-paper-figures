"""Fig. 2: bursting at Oh 0.025, 0.030 and 0.035: the whole cavity (upper rows) and the passage through closure (lower rows).

Puts together the frames in snapshots/ (drawn by snapshot.py) and the letters, times and colour bars drawn here. data/frames.csv lists the frames in their order. Needs pdflatex.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from matplotlib import colormaps
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import style    # noqa: E402
from layout import BLOCK, BOX, FAN, GAP, HEIGHT, LEFT, NORM, ROW, TICKS, WIDTH    # noqa: E402
from shared import rows    # noqa: E402

PAGE = 3 * BLOCK + 1.6


def time(kind, tau, first):
    if first:
        return r"$\tau'=0$"
    if kind == "wide":
        return rf"$\tau={tau:.2f}$"
    digits = max(0, 1 - int(np.floor(np.log10(abs(1e3 * tau)))))
    return rf"$10^3\tau={1e3 * tau:.{digits}f}$"


def lettering(table):
    """Everything but the frames, on a transparent page; also the place of every frame in mm."""
    fig, places = style.figure(PAGE), []
    fig.patch.set_visible(False)
    for i, oh in enumerate(dict.fromkeys(f["Oh"] for f in table)):
        base = (2 - i) * BLOCK + 1.4
        for kind, bottom in (("wide", base + HEIGHT["close"] + FAN), ("close", base)):
            w, h = WIDTH[kind], HEIGHT[kind]
            for k, f in enumerate(f for f in table if (f["Oh"], f["frame"]) == (oh, kind)):
                tau = float(f["tau"])
                ax = style.axes_mm(fig, LEFT + k * (w + GAP), bottom, w, h)
                places.append((LEFT + k * (w + GAP), bottom, w, f["file"]))
                z0, z1, _, r1 = BOX[kind]
                ax.set(xlim=(-r1, r1), ylim=(z0, z1), xticks=[], yticks=[])
                ax.patch.set_visible(False)
                for spine in ax.spines.values():
                    spine.set(linewidth=style.LW_MINOR, color="0.6")
                x, y, ha, va = (.04, .975, "left", "top") if kind == "wide" else (.5, .96, "center", "top") if tau < 1e-3 else (.04, .04, "left", "bottom")
                ax.text(x, y, time(kind, tau, kind == "wide" and k == 0), transform=ax.transAxes, zorder=6, ha=ha, va=va, bbox=dict(fc="white", ec="none", alpha=.8, pad=.8))
                if kind == "wide" and k == 2:                     # the window of the lower row
                    b = BOX["close"]
                    ax.add_patch(Rectangle((-b[3], b[0]), 2 * b[3], b[1] - b[0], fill=False, ec=style.INK, lw=.6, zorder=5))
            style.colour_bar(fig, ScalarMappable(NORM[kind], colormaps["Blues"]), LEFT + ROW, bottom, h, TICKS[kind], r"$|\mathbf{v}|$")
        x, low, up = LEFT + 3 * (WIDTH["wide"] + GAP) - GAP / 2, base + HEIGHT["close"], base + HEIGHT["close"] + FAN      # closure: between the third and the fourth frame
        back = fig.add_axes((0, 0, 1, 1), zorder=-1)
        back.set(xlim=(0, style.WIDTH * 25.4), ylim=(0, PAGE))
        back.axis("off")
        back.fill([x, LEFT, LEFT + ROW], [up - .35, low + .35, low + .35], color="0.93", lw=0)
        back.plot([LEFT, x, LEFT + ROW], [low + .35, up - .35, low + .35], "-", color=style.INK, lw=.6)
        back.plot([x, x], [up - .35, up + HEIGHT["wide"] + .35], color=style.INK, lw=.6, dashes=(5, 3))
        fig.text(1.9 / (style.WIDTH * 25.4), (base + BLOCK / 2) / PAGE, rf"(\textit{{{'abc'[i]}}}) $Oh={oh}$", rotation=90, ha="center", va="center")
    return fig, places


fig, places = lettering(rows(HERE / "data/frames.csv"))
style.save(fig, HERE.name)
final = style.OUTPUT / f"{HERE.name}.pdf"
with tempfile.TemporaryDirectory(dir=style.OUTPUT, prefix=".build-") as folder:
    put = lambda x, y, w, path: rf"\put({x:.5f},{y:.5f}){{\includegraphics[width={w:.5f}mm]{{{path}}}}}"
    page = [put(x, y, w, HERE / "snapshots" / name) for x, y, w, name in places] + [put(0, 0, style.WIDTH * 25.4, final)]
    (Path(folder) / "page.tex").write_text("\n".join((
        r"\documentclass{article}\usepackage{graphicx}\pagestyle{empty}\parindent0pt\pdfsuppressptexinfo-1 \pdfinfoomitdate1 \pdftrailerid{}",
        rf"\AtBeginDocument{{\pdfpagewidth{style.WIDTH:.6f}truein \pdfpageheight{PAGE:.6f}truemm }} \hoffset-1in \voffset-1in \oddsidemargin0pt \topmargin0pt \headheight0pt \headsep0pt \topskip0pt",
        r"\textwidth400mm \textheight400mm \unitlength1mm",
        rf"\begin{{document}}\vbox to 0pt{{\begin{{picture}}({style.WIDTH * 25.4:.5f},{PAGE:.5f})", *page, r"\end{picture}\vss}\end{document}")))
    run = subprocess.run(["pdflatex", "-interaction=batchmode", "-halt-on-error", "page.tex"], cwd=folder, capture_output=True, text=True, stdin=subprocess.DEVNULL)
    assert run.returncode == 0, (Path(folder) / "page.log").read_text()[-2000:]
    (Path(folder) / "page.pdf").replace(final)
