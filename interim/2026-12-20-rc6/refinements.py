"""Replay the original connectivity, including the schedules that stopped early."""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc5"))
from benchmarks import (
    MESH,
    compare_common,
    controls,
    difference,
    matched,
    require,
    targets,
)

RESTARTS = {
    "branch57": ["limit135", 57],
    "branch62": ["limit135", 62],
    "extend62": ["branch62", 62],
    "guards60": ["branch62", 60],
    "guards62": ["extend62", 62],
    "joint62": ["extend62", 62],
}


def check(work, exe):
    paths = {}

    def read(key, factor, n):
        pair = controls.inspect(work / (key + ".npz"), exe, factor, n, MESH)
        paths[key] = pair[0]
        print(key, pair[0]["rust"]["progress"], flush=True)
        return pair

    for k, file, source, factor, n in (
        ("limit135", "boundary.json", "2026-12-20-rc4", 135, 16),
        ("grid1345", "studies.json", "2026-12-20-rc5", 134.5, 32),
    ):
        old = json.loads((HERE.parent / source / file).read_bytes())["paths"][k]
        pair = read(k, factor, n)
        require(old == pair[0])
    sources = {"grid1345": pair}
    targets(paths["grid1345"], read("resume135", 135, 64)[0])
    for key, (parent, keep) in RESTARTS.items():
        ref = paths[parent]
        sources[key] = read(key, 135, 16)
        record = sources[key][0]
        require(record["history"][:keep] == ref["history"][:keep])
        require(len(record["history"]) == len(ref["history"]))
        require(record["rust"]["progress"] > ref["rust"]["progress"])
    best = "guards62"
    for key in (best, "joint62"):
        require(paths[key]["rust"]["progress"] == 1.0)
    final = difference(sources[best][1], sources["joint62"][1])
    again = read("again", 135, 16)
    require(
        [row[0] for row in again[0]["history"]]
        == [row[0] for row in paths[best]["history"]]
    )
    repeat = difference(again[1], sources[best][1])
    parents = {"half1345": "grid1345", "halfJoint": "joint62", "halfGuard": "guards62"}
    comparison = {}
    for child, parent in parents.items():
        f, n = (134.5, 64) if child == "half1345" else (135, 32)
        comparison[child] = matched(sources[parent], read(child, f, n))
    common = compare_common(work, paths, comparison, parents=parents)
    return {
        "mesh": MESH,
        "paths": paths,
        "parents": RESTARTS,
        "best": best,
        "comparison": comparison,
        "shared": common,
        "final": final,
        "repeat": repeat,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    data = check(opt.work, opt.exe)
    if opt.out:
        with opt.out.open("x", newline="\n") as fp:
            json.dump(data, fp, indent=2, allow_nan=False)
            fp.write("\n")
    else:
        require(data == json.loads((HERE / "paths.json").read_bytes()))
    print(data["best"], data["final"])
