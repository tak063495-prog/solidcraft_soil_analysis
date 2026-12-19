"""Replay additional constant-strength paths with an independent Rust audit."""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "2026-12-17-rc3"
sys.path.insert(0, str(PREVIOUS))
from matched_gravity import MESH, controls, difference, matched


def targets(before, after):
    reached = after["rust"]["progress"]
    knots = {r[0] for r in after["history"]}
    p = 0.0
    for t, *_ in before["history"]:
        if any(x <= reached and x not in knots for x in ((p + t) / 2, t)):
            raise ValueError("skipped a target")
        p = t


def check(work, exe):
    coarse = json.loads((PREVIOUS / "gravity.json").read_bytes())["paths"][
        "cross124s16k0"
    ]
    paths = {}
    diff = {}

    def read(key, f, n):
        pair = controls.inspect(work / (key + ".npz"), exe, f, n, MESH)
        paths[key] = pair[0]
        return pair

    for f in range(131, 135):
        base = read(f"grid{f}", f, 32)
        targets(coarse, base[0])
        if f == 134:
            primary = base
        after = read(f"fine{f}", f, 64)
        diff[str(f)] = matched(base, after)
    test = read("test135", 135, 64)
    targets(paths["grid133"], test[0])
    other = read("another135", 135, 64)
    targets(paths["grid132"], other[0])
    alternative = read("alt134", 134, 32)
    targets(coarse, alternative[0])
    if (
        alternative[0]["rust"]["progress"] != 1
        or alternative[0]["history"][:55] != primary[0]["history"][:55]
    ):
        raise ValueError("expected shared prefix and full gravity")
    change = difference(primary[1], alternative[1])
    limit = read("limit135", 135, 16)[0]
    previous = json.loads(
        (HERE.parent / "2026-12-17-continuation" / "slope.json").read_bytes()
    )
    if (
        previous["mesh"] != MESH
        or limit["history"][:57]
        != [[p, mm, residual] for p, f, mm, residual in previous["history"][:57]]
        or limit["rust"]["progress"] <= previous["rust"]["progress"]
    ):
        raise ValueError("different F=1.35 restart or no improvement")
    return {
        "mesh": MESH,
        "source": coarse["sha256"],
        "paths": paths,
        "comparisons": diff,
        "alternative": change,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    report = check(opt.work, opt.exe)
    print(report["comparisons"])
    if opt.out:
        with opt.out.open("x", encoding="utf8", newline="\n") as fp:
            json.dump(report, fp, indent=2, allow_nan=False)
            fp.write("\n")
    elif json.loads((HERE / "boundary.json").read_bytes()) != report:
        raise ValueError("different audit")
