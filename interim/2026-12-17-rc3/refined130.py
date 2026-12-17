"""Repeat the fixed 1.30 test at half increments and compare loading histories."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from gravity import HERE, MESH, controls, difference
from matched_gravity import matched


def read(path):
    return json.loads(path.read_bytes())


def field(path, expected, model):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError("different path")
    with np.load(path, allow_pickle=False) as data:
        if controls.signature(data) != MESH:
            raise ValueError("different mesh")
        return data["progress"], model.full(data["u"][-1])[model.ids]


def check(work, previous, exe):
    paths = read(HERE / "schedule.json")["paths"]
    a = controls.inspect(work / "grid130.npz", exe, 130, 32, MESH)
    b = controls.inspect(work / "fine130.npz", exe, 130, 64, MESH)
    if a[0] != paths["grid130"]:
        raise ValueError("wrong parent")
    diff = matched(a, b)
    print("fixed", diff, flush=True)
    model = controls.plane.Plane(4, 2)
    reduced = read(HERE.parent / "2026-12-17-rc2" / "nested.json")["paths"]["grid8"]
    q, z = field(previous / "grid8.npz", reduced["sha256"], model)
    if (
        q[-1, 0] != 1
        or q[-1, 5] != 1.30
        or reduced["divisions"] != 8
        or not reduced["selected"]
    ):
        raise ValueError("different reduction target")
    compare = [
        difference(x, z) if p["rust"]["progress"] == 1 else None for p, x in (a, b)
    ]
    print("vs staged", compare, flush=True)
    return {
        "mesh": MESH,
        "original": a[0]["sha256"],
        "refined": b[0],
        "fixed_difference": diff,
        "staged_source": reduced["sha256"],
        "staged_differences": compare,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("previous", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    data = check(opt.work, opt.previous, opt.exe)
    if opt.out:
        with opt.out.open("x", encoding="utf8", newline="\n") as f:
            json.dump(data, f, indent=2, allow_nan=False)
            f.write("\n")
    elif data != read(HERE / "refined130.json"):
        raise ValueError("changed refinement")
