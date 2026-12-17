"""Check every trial from the fixed F=1.24 loading schedule, including cutbacks."""

import argparse
import json
from pathlib import Path

from matched_gravity import HERE, MESH, controls, matched


def check(work, exe):
    coarse = json.loads((HERE / "gravity.json").read_bytes())["paths"]["cross124s16k0"]
    middle = json.loads((HERE / "bisected.json").read_bytes())["refined"]
    src = controls.inspect(work / "half124local.npz", exe, 124, 32, MESH)
    if src[0] != middle:
        raise ValueError("wrong refinement source")
    cases = {}
    for name, f, n in (
        ("grid124", 124, 64),
        ("grid125", 125, 32),
        ("grid130", 130, 32),
        ("grid135", 135, 32),
        ("half124guide", 124, 32),
    ):
        row = controls.inspect(work / (name + ".npz"), exe, f, n, MESH)
        after = row[0]
        parent = middle if n == 64 else coarse
        q = {v[0] for v in after["history"]}
        p = 0.0
        for t, *_ in parent["history"]:
            if any(
                k <= after["rust"]["progress"] and k not in q for k in ((p + t) / 2, t)
            ):
                raise ValueError("missing loading target")
            p = t
        cases[name] = after
        if name == "grid124":
            diff = matched(src, row)
    return {
        "mesh": MESH,
        "source": coarse["sha256"],
        "middle": middle["sha256"],
        "paths": cases,
        "difference": diff,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    data = check(opt.work, opt.exe)
    print(data["difference"])
    if opt.out:
        with opt.out.open("x", encoding="utf8", newline="\n") as f:
            json.dump(data, f, indent=2, allow_nan=False)
            f.write("\n")
    elif data != json.loads((HERE / "schedule.json").read_bytes()):
        raise ValueError("changed schedule results")
