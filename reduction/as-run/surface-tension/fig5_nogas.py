"""n2-nogas-sigma (appendix): m5-final with four more surface tensions. Usage: fig5_nogas.py RUN_ROOT

RUN_ROOT holds the run folders (collapse.txt, read only). Writes data/fig5/gasfree-<sigma>.csv for the new runs,
data/fig5-runs-nogas.json, which is data/fig5-runs.json with those runs added, and draws n2-nogas-sigma (m5_final.py). m5-final and its tables stay as they are.
"""
import json
import subprocess
import sys
from pathlib import Path

from common import DATA
from fig5_runs import CONFIG, from_folders

NEW = {"B5-h1": .125, "B5-h2": .1767767, "B5-h3": .3535534, "B5-h4": .7071068}
HEAD = "r_j,v_j,rdot_j,tau,z_b,valid\n"


def write(name, words, rows):
    with open(DATA / "fig5" / name, "w") as out:
        out.write(f"# {words}\n{HEAD}")
        out.writelines(f"{r:.7g},{v:.8g},{d:.6g},{t:.9g},{z:.9g},{int(r >= CONFIG['first_valid'])}\n" for t, r, v, d, z in rows)
    print(name, len(rows), "rows, r_j", f"{rows[0, 1]:.5g} to {rows[-1, 1]:.5g}")


def main(root):
    config = json.loads((DATA / "fig5-runs.json").read_text())
    for run, sigma in NEW.items():
        name = f"gasfree-{sigma:.4g}.csv"
        write(name, f"sigma/sigma_0={sigma:.7g}; whole bubble WITHOUT gas, Oh=0.03, sigma changed at the cut; run {run}", from_folders([root / run], CONFIG["first_valid"], sigma))
        config["runs"].append(dict(sigma=sigma, source=f"fig5/{name}"))
    config["runs"].sort(key=lambda r: r["sigma"])
    head = dict(stem="n2-nogas-sigma") | {k: v for k, v in config.items() if k != "runs"} | dict(status="INTERIM")
    (DATA / "fig5-runs-nogas.json").write_text("{\n" + "".join(f" {json.dumps(k)}: {json.dumps(v)},\n" for k, v in head.items()) + ' "runs": [\n  ' + ",\n  ".join(map(json.dumps, config["runs"])) + "\n ]\n}\n")
    subprocess.run([sys.executable, "m5_final.py", "fig5-runs-nogas.json"], check=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
