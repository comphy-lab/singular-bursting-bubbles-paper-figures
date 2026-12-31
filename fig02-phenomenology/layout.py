"""Windows, colour scales and sizes in mm of the frames of Fig. 2."""
import style
from matplotlib.colors import Normalize, PowerNorm

BOX = {"wide": (-2.15, 1.75, 0., 1.44), "close": (-1.72, -.82, 0., .58)}      # z from, to; r from, to
NORM = {"wide": PowerNorm(.5, 0, 10), "close": Normalize(0, 50)}
TICKS = {"wide": [1, 4, 8], "close": [10, 25, 40]}
COUNT = {"wide": 5, "close": 4}                      # frames in a row
LEFT, GAP, ROW_GAP, FAN = 5.2, 1.2, 1.2, 4.9         # FAN: room between the rows for the lines that show where in time the lower row lies
ROW = style.WIDTH * 25.4 - 15.2 - LEFT
WIDTH = {k: (ROW - (n - 1) * GAP) / n for k, n in COUNT.items()}
HEIGHT = {k: WIDTH[k] * (BOX[k][1] - BOX[k][0]) / (2 * BOX[k][3]) for k in BOX}
BLOCK = HEIGHT["wide"] + HEIGHT["close"] + ROW_GAP + FAN + 1.2
