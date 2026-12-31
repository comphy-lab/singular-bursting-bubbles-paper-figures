"""Checks records.csv and pins.lock against each other, the data files and the sources that can be reached. Reports only: it always ends without an error code.

Usage: python check.py [--offline]      A clone of the hybrid repository or of Bursting-Bubble elsewhere is used if HYBRID or BURSTING_BUBBLE names its folder.
MISMATCH: something is there and does not agree. UNAVAILABLE: a source could not be reached, so nothing is known.
"""
import csv
import hashlib
import importlib.metadata
import os
import platform
import subprocess
import sys
import tomllib
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STATUS = "recorded", "inferred", "not recorded", "to come", "not a run"
NO_RUN = {"shared/oh-colours.csv", "fig03-collapse/data/frames.csv", "fig08-two-rescalings/data/frames.csv", "fig05-no-surface-tension/data/runs.csv", "fig15-ideal-jet-sigma/data/runs.csv"}
mismatch, unavailable = [], []


def git(*args):
    """Output of git, or None if it fails."""
    try:
        x = subprocess.run(["git", *args], capture_output=True, timeout=30, stdin=subprocess.DEVNULL, env={**os.environ, "GIT_TERMINAL_PROMPT": "0", "GIT_SSH_COMMAND": "ssh -o BatchMode=yes"})
    except (OSError, subprocess.TimeoutExpired):
        return None
    return x.stdout if x.returncode == 0 else None


def records(pins):
    with open(ROOT / "records.csv", newline="") as handle:
        rows = list(csv.DictReader(line for line in handle if line[0] != "#"))
    tags, commits, drivers = pins["hybrid"]["tags"], pins["bursting-bubble"]["commits"], pins["drivers"]
    named = set()
    for r in rows:
        where = f"{r['figure']}, {r['item']}"
        if r["status"] not in STATUS:
            mismatch.append(f"{where}: unknown status '{r['status']}'")
        for path in r["data"].split("; "):
            named.add(path)
            if not (ROOT / path).exists():
                mismatch.append(f"{where}: no file {path}")
        code, commit = (r[k].split("; ") if r[k] else [] for k in ("code", "commit"))
        if len(code) != len(commit):
            mismatch.append(f"{where}: {len(code)} codes but {len(commit)} commits")
        for c, h in zip(code, commit):
            good = h in drivers if c == "driver" else h in commits if c == "Bursting-Bubble" else h == c == "not recorded" or tags.get(c) == h
            if not good:
                mismatch.append(f"{where}: {c} {h} is not in pins.lock")
        if r["status"] == "recorded" and "not recorded" in code:
            mismatch.append(f"{where}: called recorded, but a code is not")
    data = {str(p.relative_to(ROOT)) for d in [ROOT / "shared", *ROOT.glob("*/data")] for p in d.rglob("*") if p.is_file()}
    mismatch.extend(f"{p}: no record" for p in sorted(data - named - NO_RUN))
    return rows


def hybrid(pin, offline):
    folder = os.environ.get("HYBRID")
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


def bursting_bubble(pin):
    folder = os.environ.get("BURSTING_BUBBLE")
    for commit, note in pin["commits"].items():
        blob = git("-C", folder, "show", f"{commit}:{pin['file']}") if folder else None
        if blob is None:
            unavailable.append(f"Bursting-Bubble {commit[:12]}" + ("" if folder else ": set BURSTING_BUBBLE to a clone"))
        elif "sha256:" + hashlib.sha256(blob).hexdigest() != note.split(";")[0]:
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
    rows = records(pins)
    hybrid(pins["hybrid"], "--offline" in sys.argv)
    bursting_bubble(pins["bursting-bubble"])
    packages(pins["python-of-the-figures"])
    count = Counter(r["status"] for r in rows)
    print(f"{len(rows)} records: " + ", ".join(f"{count[s]} {s}" for s in STATUS))
    for word, found in (("MISMATCH", mismatch), ("UNAVAILABLE", unavailable)):
        print(f"{word}: {len(found) or 'none'}")
        for line in found:
            print("  " + line)


if __name__ == "__main__":
    main()
