"""Audit fixed-strength runs on the original mesh, including stopped paths."""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-17-rc2"))
from compare import MESH, controls, difference

FACTORS = (121, 123, 124, 125, 130)


def compare_pair(coarse, fine):
    (a, x), (b, y) = coarse, fine
    if (
        a["factor"] != b["factor"]
        or (a["steps"], b["steps"]) != (16, 32)
        or a["sha256"] == b["sha256"]
        or a["history"] == b["history"]
    ):
        raise ValueError("expected distinct increments at equal strength")
    if any(v["rust"]["progress"] != 1 for v in (a, b)):
        return None
    if [v[0] for v in a["history"]] == [v[0] for v in b["history"]]:
        raise ValueError("identical load schedules")
    return difference(x, y)


def run(work, exe):
    paths = {}
    pairs = {}
    for f in FACTORS:
        records = []
        for n in (16, 32):
            key = f"cross{f}s{n}k0"
            rec, xy = controls.inspect(work / (key + ".npz"), exe, f, n, MESH)
            paths[key] = rec
            records.append((rec, xy))
        pairs[str(f)] = compare_pair(*records)
        print(f, pairs[str(f)], flush=True)
    return {"mesh": MESH, "paths": paths, "differences": pairs}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    table = run(opt.work, opt.exe)
    if opt.out:
        with opt.out.open("x", encoding="utf8", newline="\n") as fp:
            json.dump(table, fp, indent=2, allow_nan=False)
            fp.write("\n")
    elif table != json.loads((HERE / "gravity.json").read_bytes()):
        raise ValueError("different fixed-strength histories")
