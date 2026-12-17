"""Compare local restart attempts with the archived F=1.35 limit path.

These additional solver experiments are separate from the beta's checks ZIP.
Only accepted states are replayed. An incomplete run is not evidence for
physical collapse at that load.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from gravity import HERE, MESH, controls


def replay(work, source, exe):
    reference = json.loads(controls.FIXTURE.read_bytes())
    old, _ = controls.inspect(source, exe, 135, 16, MESH)
    if old["sha256"] != reference["sha256"] or old["rust"] != reference["rust"]:
        raise ValueError("different limit path")
    results = {}
    for k in (65, 66, 67, 68):
        name = f"final{k}"
        file = work / (name + ".npz")
        with (
            np.load(source, allow_pickle=False) as a,
            np.load(file, allow_pickle=False) as b,
        ):
            for key in ("progress", "u"):
                np.testing.assert_array_equal(a[key][:k], b[key][:k])
        row, _ = controls.inspect(file, exe, 135, 16, MESH)
        results[name] = {"shared": k, "sha256": row["sha256"], "rust": row["rust"]}
    for name, steps in (("finish125", 64), ("finish130", 64), ("finish135", 32)):
        row, _ = controls.inspect(work / (name + ".npz"), exe, 135, steps, MESH)
        results[name] = {"shared": 0, "sha256": row["sha256"], "rust": row["rust"]}
    return {
        "mesh": MESH,
        "original": old["sha256"],
        "previous": old["rust"],
        "trials": results,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("source", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    table = replay(opt.work, opt.source, opt.exe)
    if opt.out:
        with opt.out.open("x", encoding="utf8", newline="\n") as f:
            json.dump(table, f, indent=2, allow_nan=False)
            f.write("\n")
    elif table != json.loads((HERE / "restarts135.json").read_bytes()):
        raise ValueError("different restart histories")
