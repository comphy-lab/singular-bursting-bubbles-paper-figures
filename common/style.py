"""Shared figure style.

Every figure is saved at the text width of the JFM class (32 pc = 134.9 mm) and
included without rescaling. All lettering has the size of the captions.
"""
from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.text import Text

OUTPUT = Path(__file__).resolve().parents[1] / "output"

WIDTH = 32 * 12 / 72.27  # JFM \textwidth, 32 pc, in inches (134.9 mm)

# The caption size of the class, \footnotesize = 8.7bp, with its first- and
# second-order scripts. TeX and the text sizes below count in pt, 72.27 to the inch.
FONT_BP = 8.7
FONT, SCRIPT, SCRIPTSCRIPT = FONT_BP * 72.27 / 72, 6.37477, 4.80296

# Line widths and marker diameters, in bp.
LW_DATA, LW_THEORY, LW_SPINE, LW_TICK, LW_MINOR = 1.2, 1.0, 0.6, 0.5, 0.4
LW_THIN = 0.5       # overlaid profiles, streamlines and reference lines
MARKER, MARKER_EDGE = 4.5, 0.4
TICK_LENGTH, MINOR_LENGTH, TICK_PAD, LABEL_PAD = 3, 1.7, 2.5, 2

ROW = 4.1           # line spacing of the keys, mm
# Vertical colour bar, its distance from the panels and from its label, mm.
BAR_WIDTH, BAR_GAP, BAR_LABEL = 3, 2.5, 5.6

INK, GREY, BAND = "#000000", "#666666", "#EBEBEB"
INTERFACE = "#D55E00"


def configure():
    """Match the fonts of the JFM class (newtxtext and newtxmath)."""
    matplotlib.rcParams.update({
        "text.usetex": True,
        "font.family": "serif",
        "text.latex.preamble": r"\usepackage{newtxtext}\usepackage{newtxmath}\usepackage{amsmath}"
                               rf"\DeclareMathSizes{{{FONT:.5f}}}{{{FONT:.5f}}}"
                               rf"{{{SCRIPT}}}{{{SCRIPTSCRIPT}}}",
        **dict.fromkeys(("font.size", "axes.labelsize", "axes.titlesize", "xtick.labelsize",
                         "ytick.labelsize", "legend.fontsize", "legend.title_fontsize"), FONT),
        "axes.labelpad": LABEL_PAD, "legend.frameon": False,
        "axes.linewidth": LW_SPINE, "lines.linewidth": LW_DATA,
        "lines.markersize": MARKER, "lines.markeredgewidth": MARKER_EDGE,
        "pdf.fonttype": 42, "figure.dpi": 100, "savefig.dpi": 600,
    })


def figure(height_mm):
    """Return a figure of the text width at printed size."""
    configure()
    return plt.figure(figsize=(WIDTH, height_mm / 25.4))


def axes_mm(fig, left, bottom, width, height):
    """Add axes at a position given in millimetres on the printed page."""
    w, h = (25.4 * v for v in fig.get_size_inches())
    return fig.add_axes([left / w, bottom / h, width / w, height / h])


def style_axes(ax):
    ax.tick_params(which="major", direction="in", top=True, right=True,
                   width=LW_TICK, length=TICK_LENGTH, pad=TICK_PAD)
    ax.tick_params(which="minor", direction="in", top=True, right=True,
                   width=LW_MINOR, length=MINOR_LENGTH)


def panel(ax, letter):
    """Place an italic panel letter above the left end of the frame."""
    ax.annotate(rf"(\textit{{{letter}}})", (0, 1), xycoords="axes fraction", xytext=(0, 4),
                textcoords="offset points", ha="left", va="baseline", annotation_clip=False)


def colour_bar(fig, mappable, left, bottom, height, ticks, label):
    """Vertical colour bar beside panels that end at `left`, as tall as their block."""
    cax = axes_mm(fig, left + BAR_GAP, bottom, BAR_WIDTH, height)
    bar = fig.colorbar(mappable, cax=cax, ticks=ticks)
    bar.set_label(label)
    cax.yaxis.set_label_coords(1 + BAR_LABEL / BAR_WIDTH, 0.5)
    bar.outline.set_linewidth(LW_SPINE)
    cax.minorticks_off()
    cax.tick_params(width=LW_TICK, length=TICK_LENGTH, pad=TICK_PAD)
    return bar


class Key:
    """A key drawn on a millimetre grid, so that its entries align exactly."""

    def __init__(self, fig, left, bottom, width, height):
        self.ax = axes_mm(fig, left, bottom, width, height)
        self.ax.set(xlim=(0, width), ylim=(0, height), label="key")
        self.ax.set_axis_off()

    def text(self, x, y, label, **kw):
        self.ax.text(x, y - 1, label, va="baseline", **kw)  # digits are 2 mm high

    def marker(self, x, y, label, **kw):
        self.ax.plot(x + 1, y, ls="None", clip_on=False, **{"mec": "none", **kw})
        self.text(x + 2.7, y, label)

    def line(self, x, y, label, **kw):
        self.ax.plot([x, x + 6.5], [y, y], lw=LW_THEORY, **kw)
        self.text(x + 8, y, label)


def shade(colour, strength):
    """Mix a colour with white; strength 1 keeps the colour."""
    return tuple(1 - strength * (1 - c) for c in to_rgb(colour))


def unused_labels(fig):
    """Labels of ticks beyond the axis limits, which matplotlib keeps but does not draw."""
    unused = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            low, high = sorted(axis.get_view_interval())
            slack = 1e-9 * (high - low)
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if not low - slack <= tick.get_loc() <= high + slack:
                    unused |= {tick.label1, tick.label2}
    return unused


def check_labels(fig, stem):
    """Every label must be asked for at the caption size and lie on the page. TeX boxes hold some empty space, hence 1 pt of slack."""
    fig.canvas.draw()
    page, unused, slack = fig.bbox, unused_labels(fig), fig.dpi / 72
    labels = [text for text in fig.findobj(Text) if text.get_visible() and text.get_text().strip() and text not in unused]
    wrong = [text.get_text() for text in labels if abs(text.get_fontsize() - FONT) > 1e-6]
    assert not wrong, (stem, "not at the caption size", wrong)
    boxes = [(text.get_text(), text.get_window_extent()) for text in labels]
    outside = [label for label, box in boxes if box.x0 < page.x0 - slack or box.y0 < page.y0 - slack or box.x1 > page.x1 + slack or box.y1 > page.y1 + slack]
    assert not outside, (stem, "off the page", outside)


def save(fig, stem):
    """Write the vector PDF at printed size and check its lettering and page bounds."""
    OUTPUT.mkdir(exist_ok=True)
    check_labels(fig, stem)
    # Each run works in its own folder and replaces the figure in one step.
    with tempfile.TemporaryDirectory(dir=OUTPUT, prefix=".build-") as folder:
        full, small = Path(folder) / "full.pdf", Path(folder) / "small.pdf"
        fig.savefig(full, metadata={"CreationDate": None})
        plt.close(fig)
        if shutil.which("gs") is None:
            small = full
        else:
            # Ghostscript only subsets the embedded fonts; images stay lossless.
            subprocess.run(["gs", "-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite",
                            "-dCompatibilityLevel=1.7", "-dAutoRotatePages=/None",
                            "-dDownsampleColorImages=false", "-dAutoFilterColorImages=false",
                            "-dColorImageFilter=/FlateEncode", f"-sOutputFile={small}", str(full)],
                           check=True)
        small.replace(OUTPUT / f"{stem}.pdf")
