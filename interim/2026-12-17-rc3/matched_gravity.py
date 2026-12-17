"""Check that every completed coarse interval was bisected at the same strength."""

import argparse
import json
from pathlib import Path

from gravity import HERE, MESH, controls, difference


def matched(a, b):
    before, x = a
    after, y = b
    if before["factor"] != after["factor"] or before["steps"] * 2 != after["steps"]:
        raise ValueError("incompatible strength or subdivision")
    if before["rust"]["progress"] != 1:
        raise ValueError("incomplete source path")
    q = {row[0] for row in after["history"]}
    end = after["rust"]["progress"]
    p = 0.0
    for t, *_ in before["history"]:
        if any(k <= end and k not in q for k in ((t + p) / 2, t)):
            raise ValueError("missing coarse endpoint or midpoint")
        p = t
    return difference(x, y) if end == 1 else None


def report(work, exe):
    baseline = json.loads((HERE / "gravity.json").read_bytes())["paths"][
        "cross124s16k0"
    ]
    src = controls.inspect(work / "cross124s16k0.npz", exe, 124, 16, MESH)
    if baseline != src[0]:
        raise ValueError("different source")
    new = controls.inspect(work / "half124local.npz", exe, 124, 32, MESH)
    return {
        "mesh": MESH,
        "source": baseline["sha256"],
        "refined": new[0],
        "difference": matched(src, new),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    data = report(opt.work, opt.exe)
    print(data["difference"])
    if opt.out:
        with opt.out.open("x", encoding="utf8", newline="\n") as f:
            json.dump(data, f, indent=2, allow_nan=False)
            f.write("\n")
    elif data != json.loads((HERE / "bisected.json").read_bytes()):
        raise ValueError("different refinement")
