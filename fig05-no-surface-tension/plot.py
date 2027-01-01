"""Fig. 5: jets in gas with the surface tension changed at the cut, Oh 0.030. Drawn by common/tension_figure.py."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
from tension_figure import draw    # noqa: E402

draw(HERE, "with-gas", cover=1.16, upper=5.6065, cuts=(r"$\ell_c=5\times10^{-4}\,(\simeq r_m/2)$", r"$\ell_c=1.83\times10^{-4}\,(\simeq r_m/5)$"))
