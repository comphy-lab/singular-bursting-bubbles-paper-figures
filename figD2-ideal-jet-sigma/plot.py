"""Fig. D2: jets without gas, with the surface tension changed at the cut, Oh 0.030. Drawn by common/tension_figure.py."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
from tension_figure import draw    # noqa: E402

draw(HERE, "without-gas")
