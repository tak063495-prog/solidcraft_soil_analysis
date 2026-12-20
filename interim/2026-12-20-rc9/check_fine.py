"""Audit the fine cycle using the full material update and 600 free equations."""

import argparse
import json

import numpy as np
from fine import HERE, Path

# isort: split
from check_cycle import compare, digest, require


def check(work, side, weekly=None, base=None):
    item = compare(work, 5, side, weekly, True, full_depth5=True)
    if base:
        old = base / f"mixed{side}.npz"
        key = "4" + side
        source = HERE.parent / "2026-12-20-rc8/mixed.json"
        require(
            digest(old) == json.loads(source.read_bytes())[key]["sha256"], "wrong d4"
        )
        with np.load(old) as a, np.load(work / f"fine{side}.npz") as b:
            diff = np.max(abs(a["u"] - b["u"]), axis=1)
            require(
                diff.shape == (4156,) and np.isfinite(diff).all(), "invalid difference"
            )
        print("d4 to d5", side, diff.max(), 1 + diff.argmax(), flush=True)
        item.update(delta=diff.tolist(), coarse=digest(old))
    return item


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("work", type=Path)
    p.add_argument("side", choices=("plus", "minus"))
    p.add_argument("--weekly", type=Path)
    p.add_argument("--base", type=Path)
    p.add_argument("--save", action="store_true")
    args = p.parse_args()
    report = check(args.work, args.side, args.weekly, args.base)
    dest = HERE / f"fine-{args.side}.json"
    if args.save:
        require(args.weekly and args.base, "missing references")
        with dest.open("x", newline="\n") as f:
            json.dump(report, f, allow_nan=False, separators=(",", ":"))
            f.write("\n")
    else:
        raw = json.loads(dest.read_bytes())
        for k, v in report.items():
            require(v is None or v == raw[k], "different " + k)
        print("verified", args.side, len(report["rows"]))
