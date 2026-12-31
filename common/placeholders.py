"""One switch for everything in Figs. 4, 12 and 13 that is not data. SHOW = False removes all of it.

Placeholders are light grey, dashed or open, and carry the word PLACEHOLDER in the panel. They are no results.
"""
SHOW = True
GREY = "0.68"
OPEN = dict(ls="none", marker="o", ms=5.4, mfc="white", mec=GREY, mew=.9)


def word(ax, x, y, text="PLACEHOLDER", **kw):
    if SHOW:
        ax.text(x, y, text, **{"transform": ax.transAxes, "color": "0.45", "ha": "center", "va": "center", "zorder": 9, **kw})
