"""Check one diagnostic executable and preserve every trial, including rejections."""

import argparse
import json
import os
from pathlib import Path

from compare import check, events, load, require
from experiment import HERE, REFERENCE, replay, sources
from screen import PLAN, expected_sources

CONTROLS = {"ilu0", "ilut"}
KEY = "trace_without_binary_and_timings"


def verify_build(info):
    require(info["plan"] == list(PLAN), "different plan")
    require(info["parent"] == replay.sha(REFERENCE), "different input")
    require(info["files"] == expected_sources(), "different sources")


def evaluate(key, rows, binary):
    opts = PLAN[key]
    kind = "ilu0" if opts is None else "ilut"
    result = check(rows, kind, binary, ilut=opts)
    if key in CONTROLS:
        previous = load(HERE / "evidence/comparison.json")["runs"][kind]["new"]
        require(previous[KEY] == result[KEY], "different control history")
    return {"ilut": opts, "reason": rows[-1]["reason"], **result}


def summarize(directory):
    info = load(directory / "build.json")
    verify_build(info)
    results = {}
    for key in PLAN:
        path = directory / (key + ".jsonl")
        results[key] = evaluate(key, events(path), info["binary"])
        results[key]["sha256"] = replay.sha(path)
    return {
        "build_sha256": replay.sha(directory / "build.json"),
        "controls_checked": sorted(CONTROLS),
        "runs": results,
    }


def retain(directory, output):
    info = load(directory / "build.json")
    exe = (
        directory
        / "target/release/examples"
        / ("replay.exe" if os.name == "nt" else "replay")
    )
    require(
        sources(directory) == info["files"] and replay.sha(exe) == info["binary"],
        "build changed",
    )
    result = summarize(directory)
    output.mkdir(parents=True)
    for name in ["build.json", *(key + ".jsonl" for key in PLAN)]:
        (output / name).write_bytes((directory / name).read_bytes())
    require(summarize(output) == result, "copy changed")
    (output / "summary.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    print(json.dumps(retain(args.source, args.out), indent=2))
