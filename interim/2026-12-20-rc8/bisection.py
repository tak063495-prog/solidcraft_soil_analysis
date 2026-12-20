"""Replay full-interval refinements on the original mesh, retaining all required loads."""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "2026-12-20-rc7"
sys.path.insert(0, str(PREVIOUS))
from midpoint_paths import MESH, compare_common, controls, matched, require


def check(work, exe, ordered=False):
    old = json.loads((PREVIOUS / "local.json").read_bytes())["paths"]
    paths = {}
    fields = {}
    parents = {}
    changes = {}
    for name, n in (("baseA", 16), ("halfRedo", 32), ("extra", 32), ("seek", 32)):
        path = work / (name + ".npz")
        item, vec = controls.inspect(path, exe, 135, n, MESH)
        print("replayed", name, item["rust"], flush=True)
        paths[name] = item
        fields[name] = vec
        if name in old:
            require(item == old[name])
        if ordered:
            again, _ = controls.inspect(path, exe, 135, n, MESH, ordered=True)
            require(
                again["history"] == item["history"]
                and again["sha256"] == item["sha256"]
            )
        if name == "baseA":
            continue
        base = paths["baseA"]
        changes[name] = matched((base, fields["baseA"]), (item, vec))
        parents[name] = "baseA"
        prev = 0.0
        loads = {row[0] for row in item["history"]}
        for t, *_ in base["history"]:
            for goal in ((prev + t) / 2, t):
                require(goal > max(loads) or goal in loads)
            prev = t
        if name != "halfRedo":
            keep = 99 if name == "extra" else 122
            require(item["history"][:keep] == paths["halfRedo"]["history"][:keep])
    require(paths["seek"]["rust"]["progress"] > paths["halfRedo"]["rust"]["progress"])
    shared = compare_common(work, paths, changes, parents=parents)
    return {"mesh": MESH, "paths": paths, "shared": shared}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--ordered", action="store_true")
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    data = check(opt.work, opt.exe, opt.ordered)
    if opt.out:
        with opt.out.open("x", newline="\n") as fp:
            json.dump(data, fp, indent=2, allow_nan=False)
            fp.write("\n")
    else:
        require(data == json.loads((HERE / "bisection.json").read_bytes()))
    for name, item in data["shared"].items():
        print(name, len(item["rows"]), item["rows"][-1], flush=True)
