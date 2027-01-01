"""The runs without gas of data/curves/fem_sigma_*_nail.csv (build_sigma.py) as tables for Fig. 5, and data/fig5-runs.json that names them. Usage: fig5_tables.py

Writes data/fig5/gasfree-<sigma>.csv. Only for this set; another set needs its own tables or folders and an edited data/fig5-runs.json (see fig5_runs.py). It overwrites that file.
"""
import json
import re

import numpy as np

from common import DATA
from speeds import speeds

(DATA / "fig5").mkdir(exist_ok=True)
runs = []
for path in (DATA / "curves").glob("fem_sigma_*_nail.csv"):
    word = re.search(r"surface tension (\S+)", path.read_text().split("\n", 1)[0])[1].rstrip(";,")
    top, _, bottom = word.partition("/")
    sigma = {"on": 1., "off": 0.}[word] if word in ("on", "off") else float(top) / float(bottom or 1)
    t, r, v, _, _, rdot, _ = speeds(path.stem, time=True).T
    a = np.genfromtxt(DATA / "radius" / path.name, delimiter=",", skip_header=1)
    z = np.interp(r, a[:, 1], a[:, 2])
    name = f"fig5/gasfree-{sigma:.4g}.csv"
    with open(DATA / name, "w") as out:
        out.write(f"# sigma/sigma_0={sigma:.7g}; whole bubble WITHOUT gas, Oh=0.03, sigma changed at the cut; UNDER CHECK: the volume of the cavity was held at the cut\nr_j,v_j,rdot_j,tau,z_b,valid\n")
        out.writelines(f"{x[0]:.7g},{x[1]:.8g},{x[2]:.6g},{x[3]:.9g},{x[4]:.9g},1\n" for x in zip(r, v, rdot, t, z))
    runs.append(dict(sigma=round(sigma, 7), source=name))
runs.sort(key=lambda r: r["sigma"])
head = dict(status="INTERIM: runs being checked", since="from the cut on", marks=[.001, .005, .01, .02, .03], sigma_shown=[.1, 10], first_valid=7.5e-4, interfaces="interfaces-rj-interim.csv", exact=False)
lines = [f' {json.dumps(k)}: {json.dumps(v)},' for k, v in head.items()]
(DATA / "fig5-runs.json").write_text("{\n" + "\n".join(lines) + '\n "runs": [\n  ' + ",\n  ".join(json.dumps(r) for r in runs) + "\n ]\n}\n")
