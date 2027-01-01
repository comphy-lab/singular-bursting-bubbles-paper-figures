"""Follows every record: records.csv -> parameter file or command -> version -> the state the run started from.

Usage: python check.py [--offline]

It needs clones of bursting-bubble-hybrid and Bursting-Bubble beside this repository, or in the folders that HYBRID and BURSTING_BUBBLE name.
MISMATCH: something is there and does not agree; exit code 1. UNAVAILABLE: a source could not be reached, so nothing is known; exit code 2.
Otherwise the exit code is 0.
"""
import csv
import hashlib
import importlib.metadata
import os
import platform
import re
import subprocess
import sys
import tomllib
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STATUS = "recorded", "inferred", "not recorded", "to come", "not a run"
NO_RUN = {"shared/oh-colours.csv", "fig03-collapse/data/frames.csv", "figC1-two-rescalings/data/frames.csv", "fig05-no-surface-tension/data/runs.csv", "figD2-ideal-jet-sigma/data/runs.csv", "reduction/data/basilisk-jet-rows.csv.gz"}
mismatch, unavailable = [], []


def git(*args):
    """Output of git, or None if it fails."""
    try:
        x = subprocess.run(["git", *args], capture_output=True, timeout=30, stdin=subprocess.DEVNULL, env={**os.environ, "GIT_TERMINAL_PROMPT": "0", "GIT_SSH_COMMAND": "ssh -o BatchMode=yes"})
    except (OSError, subprocess.TimeoutExpired):
        return None
    return x.stdout if x.returncode == 0 else None


def read(path, name):
    """Rows of a CSV file in a clone, keyed by one column."""
    with open(path, newline="") as handle:
        return {r[name]: r for r in csv.DictReader(handle)}


def parts(chain, versions):
    """Runs of a chain with their versions: "jet.1 to .3" becomes jet.1, jet.2, jet.3."""
    for run, version in zip(chain, versions):
        if m := re.fullmatch(r"(.+)\.(\d+) to \.(\d+)", run):
            yield from ((f"{m[1]}.{i}", version) for i in range(int(m[2]), int(m[3]) + 1))
        else:
            yield run, version


def records():
    """records.csv against the files of this repository."""
    with open(ROOT / "records.csv", newline="") as handle:
        rows = list(csv.DictReader(line for line in handle if line[0] != "#"))
    items = [(r["figure"], r["item"]) for r in rows]
    named = set()
    for r in rows:
        where = f"{r['figure']}, {r['item']}"
        if r["status"] not in STATUS:
            mismatch.append(f"{where}: unknown status '{r['status']}'")
        for path in r["data"].split("; "):
            named.add(path)
            if not (ROOT / path).exists():
                mismatch.append(f"{where}: no file {path}")
        if m := re.fullmatch(r"as ((?:Fig\.|Table) \w+)(?:, (.+))?", r["chain"]):
            if not any(f == m[1] and i.startswith(m[2] or "") for f, i in items):
                mismatch.append(f"{where}: no record '{r['chain'][3:]}'")
        elif not r["chain"] and r["status"] in ("recorded", "inferred"):
            mismatch.append(f"{where}: called {r['status']}, but no run is named")
    data = {str(p.relative_to(ROOT)) for d in [ROOT / "shared", *ROOT.glob("*/data")] for p in d.rglob("*") if p.is_file()}
    mismatch.extend(f"{p}: no record" for p in sorted(data - named - NO_RUN))
    return rows


def drivers(folder):
    """Driver of every parameter file of Bursting-Bubble, from the table in its README; None without a clone."""
    if not (folder / "README.md").is_file():
        return None
    table = {}
    for line in (folder / "README.md").read_text().splitlines():
        cell = [c.strip() for c in line.strip("|").split("|")]
        if re.match(r"`oh[\d.]+-\w`$", cell[0]) and len(cell) > 7:
            table[cell[0].strip("`")] = "e35ebdc" if "e35ebdc" in cell[7] else cell[7].strip("`")
    for path in folder.glob("*/*.params"):
        name = path.stem if path.parent.name == "params" else f"{path.parent.name}/{path.stem}"
        if path.parent.name.startswith("continued"):
            table[name] = f"{path.parent.name}/wide.c"
        elif path.parent.name == "repeated":
            table[name] = table.get(path.stem)
        elif name not in table:
            mismatch.append(f"Bursting-Bubble: {name}.params is not in the table of its README")
    for name in [n for n in table if "/" not in n and not (folder / "params" / f"{n}.params").is_file()]:
        mismatch.append(f"Bursting-Bubble: no {name}.params")
        del table[name]
    return table


def links(rows, pins, clone, bubble):
    """records.csv -> parameter file or command -> version -> the state the run started from."""
    driver = drivers(bubble / pins["bursting-bubble"]["folder"])
    table = read(clone / "runs/commands.csv", "run") if (clone / "runs/commands.csv").is_file() else None
    collapses = read(clone / "runs/collapses.csv", "name") if table else None
    if driver is None:
        unavailable.append("runs of Bursting-Bubble: no clone with papers/basilisk-drivers; set BURSTING_BUBBLE")
    if table is None:
        unavailable.append("runs of bursting-bubble-hybrid: no clone with runs/commands.csv; set HYBRID")
    tags, count = pins["hybrid"]["tags"], 0
    main = [c[:7] for c in pins["hybrid"]["commits"]]
    wanted = pins["hybrid"]["stages"]
    for r in rows:
        if not r["chain"] or r["chain"].startswith("as "):
            continue
        where = f"{r['figure']}, {r['item']}"
        chain, versions = r["chain"].split("; "), r["version"].split("; ")
        if len(chain) != len(versions):
            mismatch.append(f"{where}: {len(chain)} runs but {len(versions)} versions")
            continue
        before, last = [], None
        for run, version in parts(chain, versions):
            count += 1
            found = None
            if re.match(r"oh|continued-|repeated/", run):
                if driver is not None:
                    found = driver.get(run, "")
                start = before[-1] if "/" in run and before else None
                if "/" in run and start is None:
                    mismatch.append(f"{where}: {run} has no run before it")
            elif m := re.fullmatch(r"(\S+) (first|second) stage", run):
                found = wanted[m[2]]
                if collapses is not None:
                    c = collapses.get(m[1])
                    file = clone / "runs/collapses" / m[1] / ("leg1.params" if m[2] == "first" else "second-stage.params")
                    if c is None or not file.is_file():
                        mismatch.append(f"{where}: no input files of {run}")
                    else:
                        older = re.match(r"run (\S+) of Bursting-Bubble", c["start"])
                        need = None if m[2] == "first" else older[1] if older else f"{m[1]} first stage"
                        if need and need not in before or m[2] == "first" and older:
                            mismatch.append(f"{where}: {run} starts from {c['start']}, which the chain does not have")
            elif table is not None:
                row = table.get(run)
                if row is None:
                    mismatch.append(f"{where}: no run {run} in runs/commands.csv")
                    continue
                found, last, start = row["code"].split()[-1], row, row["start"]
                if m := re.match(r"frame-(\S+), t ", start):
                    need = f"{m[1]} second stage"
                elif m := re.match(r"(neck-\S+), neck |(?:state|\S+_\d+) of (?:run )?([^\s,]+)", start):
                    need = m[1] or m[2]
                else:
                    need = None if start.startswith("t 0") else start
                if need and need not in before:
                    mismatch.append(f"{where}: {run} starts from '{start}', which the chain does not have")
            if found is not None and found != version:
                mismatch.append(f"{where}: {run} has version {version} here and '{found or 'no run of this name'}' there")
            if not (version in tags or version in main or version in pins["bursting-bubble"]["files"] or any(c.startswith(version) for c in pins["bursting-bubble"]["commits"])):
                mismatch.append(f"{where}: version {version} is not in pins.lock")
            before.append(run)
        if last and re.fullmatch(r"[\d.e-]+", r["cut"]):
            first = root(table, last["run"])
            if first is None:
                mismatch.append(f"{where}: the runs before {last['run']} cannot be followed in runs/commands.csv")
                continue
            cut = re.search(r"--(?:r-)?cut (\S+)", table[first]["options"])
            if not cut or float(cut[1]) != float(r["cut"]):
                mismatch.append(f"{where}: cut {r['cut']} here, {cut[1] if cut else 'none'} in runs/commands.csv")
    if table is not None:
        figures(rows, clone, table)
    for name, c in (collapses or {}).items():
        older = re.match(r"run (\S+) of Bursting-Bubble", c["start"])
        if older and driver is not None and older[1] not in driver:
            mismatch.append(f"collapse {name}: starts from {older[1]}, which Bursting-Bubble does not have")
    return count


def short(names):
    """{"Fig. 4", "Fig. A1", "Table B1"} as "Figs. 4, A1; Table B1"."""
    found = []
    for one, many in (("Fig.", "Figs."), ("Table", "Tables")):
        number = sorted((n.split()[1] for n in names if n.startswith(one)), key=lambda n: (not n.isdigit(), n))
        if number:
            found.append(f"{many if len(number) > 1 else one} {', '.join(number)}")
    return "; ".join(found) or "none"


def used(rows):
    """Figures behind every run and every version, from records.csv."""
    runs, versions = defaultdict(set), defaultdict(set)
    for r in rows:
        sources = [r]
        if m := re.fullmatch(r"as ((?:Fig\.|Table) \w+)(?:, (.+))?", r["chain"]):
            sources = [q for q in rows if q["figure"] == m[1] and q["item"].startswith(m[2] or "") and not q["chain"].startswith("as ")]
        for q in sources:
            if q["chain"]:
                for run, version in parts(q["chain"].split("; "), q["version"].split("; ")):
                    runs[run].add(r["figure"])
                    versions[version].add(r["figure"])
    versions["basilisk-oh0.030-5cells"] = runs["oh0.030-d"]          # that tag is the driver of this run
    return runs, versions


def figures(rows, clone, table):
    """The figures that the hybrid repository names for each tag and each run are those of records.csv."""
    runs, versions = used(rows)
    for tag, row in read(clone / "versions.csv", "tag").items():
        if row["figures"] != short(versions.get(tag, ())):
            mismatch.append(f"versions.csv, {tag}: '{row['figures']}' there, '{short(versions.get(tag, ()))}' from the records")
    for run, row in table.items():
        if row["figures"] != short(runs.get(run, ())):
            mismatch.append(f"runs/commands.csv, {run}: figures '{row['figures']}' there, '{short(runs.get(run, ()))}' from the records")


def root(table, run):
    """First part of a jet that was carried on."""
    seen = {run}
    while "carried on" in table[run]["stage"]:
        run = table[run]["start"].removeprefix("state of ")
        if run not in table or run in seen:
            return None
        seen.add(run)
    return run


def hybrid(pin, folder, offline):
    """Tags and commits of pins.lock, and every run, leg and input file, tested by the tool of that repository."""
    if folder:
        for commit in pin["commits"]:
            if git("-C", folder, "cat-file", "-e", f"{commit}^{{commit}}") is None:
                mismatch.append(f"commit {commit[:12]} is not in {folder}")
        if (tool := Path(folder) / "tools/rerun.py").is_file():
            x = subprocess.run([sys.executable, str(tool), "--check"], capture_output=True, text=True)
            lines = x.stdout.splitlines() or [x.stderr.strip()[-200:]]
            print(f"runs/ of the hybrid repository: {lines[-1]}")
            if x.returncode:
                mismatch.extend(f"hybrid repository: {line}" for line in lines[:-1] or lines)
    text = git("-C", folder, "show-ref", "--tags", "-d") if folder else None if offline else git("ls-remote", "--tags", pin["repository"])
    if text is None and not folder and not offline:                 # over ssh, for those who have no token for https
        text = git("ls-remote", "--tags", pin["repository"].replace("https://github.com/", "git@github.com:"))
    if text is None:
        unavailable.append(f"tags of {folder or pin['repository']}")
        return
    found = {}
    for line in text.decode().split("\n"):
        if line:
            commit, name = line.split()
            name = name.removeprefix("refs/tags/")
            if name.endswith("^{}") or name not in found:           # ^{}: the commit behind an annotated tag
                found[name.removesuffix("^{}")] = commit
    for tag, commit in pin["tags"].items():
        if found.get(tag) != commit:
            mismatch.append(f"tag {tag}: {found.get(tag, 'missing')} in the repository, {commit} in pins.lock")
    mismatch.extend(f"tag {tag}: not in pins.lock" for tag in sorted(set(found) - set(pin["tags"])))


def bursting_bubble(pin, folder):
    """Every driver has the sha256 of pins.lock, every file that of the table in its README, and every parameter is a number."""
    if not (folder / pin["folder"]).is_dir():
        return
    for name, want in pin["files"].items():
        path = folder / pin["folder"] / name
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != want:
            mismatch.append(f"Bursting-Bubble {name}: missing, or another sha256")
    here = folder / pin["folder"]
    for name, want in re.findall(r"^\| `([\w./-]+)` \|.*\| `([0-9a-f]{16})` \|$", (here / "README.md").read_text(), re.M):
        if not (here / name).is_file() or hashlib.sha256((here / name).read_bytes()).hexdigest()[:16] != want:
            mismatch.append(f"Bursting-Bubble {name}: missing, or not the file of its README")
    for path in sorted(here.glob("*/*.params")):
        oh = re.search(r"^Oh=([\d.]+)$", path.read_text(), re.M)
        if not oh or float(oh[1]) != float(re.match(r"oh([\d.]+)-", path.name)[1]):
            mismatch.append(f"Bursting-Bubble {path.parent.name}/{path.name}: Oh {oh[1] if oh else 'missing'}, not that of its name")
        for line in filter(None, path.read_text().splitlines()):
            if not re.fullmatch(r"\w+=[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?", line.split("#")[0].strip()) and line.split("#")[0].strip():
                mismatch.append(f"Bursting-Bubble {path.parent.name}/{path.name}: '{line}' is not NAME=NUMBER")
    for commit, want in pin["commits"].items():
        blob = git("-C", folder, "show", f"{commit}:simulationCases/burstingBubble-drillResolution.c")
        if blob is None:
            unavailable.append(f"Bursting-Bubble {commit[:12]}: not in this clone")
        elif hashlib.sha256(blob).hexdigest() != want:
            mismatch.append(f"Bursting-Bubble {commit[:12]}: the driver has another sha256")


def packages(pin):
    for name, version in pin.items():
        try:
            here = platform.python_version() if name == "python" else importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            here = "missing"
        if here != version:
            mismatch.append(f"{name}: {here} here, {version} in pins.lock")


def main():
    with open(ROOT / "pins.lock", "rb") as handle:
        pins = tomllib.load(handle)
    clone, bubble = (Path(os.environ.get(v) or ROOT.parent / n) for v, n in (("HYBRID", "bursting-bubble-hybrid"), ("BURSTING_BUBBLE", "Bursting-Bubble")))
    rows = records()
    hybrid(pins["hybrid"], str(clone) if clone.is_dir() else None, "--offline" in sys.argv)
    bursting_bubble(pins["bursting-bubble"], bubble)
    runs = links(rows, pins, clone, bubble)
    packages(pins["python-of-the-figures"])
    count = Counter(r["status"] for r in rows)
    print(f"{len(rows)} records: " + ", ".join(f"{count[s]} {s}" for s in STATUS))
    print(f"{runs} links from a record to a run followed")
    for word, found in (("MISMATCH", mismatch), ("UNAVAILABLE", unavailable)):
        print(f"{word}: {len(found) or 'none'}")
        for line in found:
            print("  " + line)
    return 1 if mismatch else 2 if unavailable else 0


if __name__ == "__main__":
    raise SystemExit(main())
