"""Bind the two extended Aitken trials to their rejected production histories."""

import argparse
import hashlib
import json
import shutil
import tempfile
from pathlib import Path

from aitken_cutbacks import MODES, assemble
from aitken_stop import FILES, HERE, REV, replay, validate
from aitken_stop_audit import (
    PARENT,
    canonical,
    check_extension,
    events,
    load,
    original,
    require,
)
from aitken_stop_audit import verify as minimum
from aitken_stop_curve import render

REFERENCE = HERE / "aitken-stop-evidence"
PREFIXES = (
    "d721c957fc7b1e9ae1420e19d6c9535f928f06ea0f7aac29ce9102dc94888787",
    "60376d32de9a29cab56f2cce8f1f7ddd562ef149297ad43c979ff5565f49c6bb",
)
MANIFEST = "0e64a126c898941b1948703d1b01aeb283f368cca292922e864215956deef860"


def audit(build, mode, rows):
    require(
        build["revision"] == REV
        and hashlib.sha256(canonical(build["files"])).hexdigest() == MANIFEST,
        "different code",
    )
    idx = MODES.index(mode)
    reference = original(REFERENCE)[idx][:-1]
    settings = load(REFERENCE / "case.json")["settings"]
    settings["maximum_newton_iterations"] = 60
    expected = {
        "kind": "source",
        "mode": mode,
        "parent": PARENT,
        "prefix": PREFIXES[idx],
        "kept": 295 + idx,
        "result": FILES["incomplete.json"],
        "settings": settings,
        "binary": build["binary"],
    }
    return check_extension(rows, reference, expected)


def verify(folder):
    build = load(folder / "build.json")
    runs = {}
    for mode in MODES:
        path = folder / (mode + ".jsonl")
        result = audit(build, mode, events(path))
        runs[mode] = {"trace_sha256": replay.sha(path), **result}
    smallest = minimum(REFERENCE)
    require(smallest == load(REFERENCE / "summary.json"), "different control")
    runs["d4096"] = smallest
    require(
        len({r["parent"] for r in runs.values()}) == 1
        and len({r["target"] for r in runs.values()}) == 3,
        "unmatched parent or target",
    )
    return {"build_sha256": replay.sha(folder / "build.json"), "runs": runs}


def plot(results):
    return render(REFERENCE, [results["runs"][key] for key in MODES])


def retain(job, work, output):
    build = validate(work, job, assembler=assemble)
    require(not output.exists(), "new evidence directory required")
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        folder = Path(tmp)
        for name in ("build.json", *(mode + ".jsonl" for mode in MODES)):
            shutil.copyfile(work / name, folder / name)
        require(build == load(folder / "build.json"), "different build")
        result = verify(folder)
        (folder / "force.svg").write_bytes(plot(result))
        with (folder / "summary.json").open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(result, indent=2, allow_nan=False), file=f)
        shutil.copytree(folder, output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--retain", type=Path, nargs=2, metavar=("JOB", "WORK"))
    args = parser.parse_args()
    if args.retain:
        retain(*(p.resolve() for p in args.retain), args.evidence.resolve())
    result = verify(args.evidence)
    require(
        canonical(result) == canonical(load(args.evidence / "summary.json"))
        and plot(result) == (args.evidence / "force.svg").read_bytes(),
        "changed report or graph",
    )
    for mode, summary in result["runs"].items():
        print(mode, summary["accepted"], summary["newton"], summary["final_force"])
