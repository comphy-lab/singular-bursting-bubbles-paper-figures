"""Table B1: maximum of We_j for the smallest neck cut, and how far it and r_m move when the neck is cut at r_m/5 or r_m/2. In per cent.

Data: shared/hybrid-jets/maxima.csv (cuts 6e-5 and near r_m/5) and fig06-regularization/data/half-rm-cuts.csv (r_m/2). "<0.1": smaller than 0.05 per cent. Empty: no such jet.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import shared as sh    # noqa: E402

out = HERE.parent / "output" / f"{HERE.name}.csv"
out.parent.mkdir(exist_ok=True)
half = {float(r["Oh"]): (float(r["max_We_j"]), float(r["r_m"])) for r in sh.rows(HERE.parent / "fig06-regularization/data/half-rm-cuts.csv")}


def change(new, old):
    p = 100 * (new / old - 1)
    return f"{p:+.1f}" if abs(p) >= .05 else "<0.1"


lines = ["Oh,max_We_j,1e4_r_m,Re_m,cut_over_r_m,change_We_j_at_r_m/5,change_We_j_at_r_m/2,change_r_m_at_r_m/5,change_r_m_at_r_m/2"]
for oh, ((cut, we, r), *more) in sh.maxima().items():
    fifth = more[0][1:] if more and oh < .044 else None              # at 0.045 and 0.050 there is no neck at the larger cuts
    others = [fifth, half.get(oh)]
    lines.append(",".join([f"{oh:.4f}", f"{we:.1f}", f"{1e4 * r:.1f}", f"{(we * r) ** .5 / oh:.1f}", f"{cut / r:.3f}", *(change(o[k], (we, r)[k]) if o else "" for k in (0, 1) for o in others)]))
out.write_text("\n".join(lines) + "\n")
