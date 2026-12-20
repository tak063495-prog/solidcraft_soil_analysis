"""Export only the d6 displacements from authenticated 128-step blocks."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc7"))
from active_contact import require, sp


def export(weekly, work):
    g = sp.chain.geometry()
    pins = {}
    for side in ("plus", "minus"):
        _, _, data, _, _, ix, *_ = sp.chain.sources(g, side)
        key, u = sp.saved(weekly, side, 6, ix, data, np.isnan(g.constraint))
        path = work / f"reference-{side}.npz"
        with path.open("xb") as fp:
            np.savez_compressed(fp, record=key, u=u)
        pins[side] = {
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "record": key,
        }
    with (HERE / "reference.json").open("x", newline="\n") as fp:
        json.dump(pins, fp, indent=2)
        fp.write("\n")


def saved(base, side, ix, data, free):
    path = base / f"reference-{side}.npz"
    if not path.exists():
        return sp.saved(base, side, 6, ix, data, free)
    pin = json.loads((HERE / "reference.json").read_bytes())[side]
    require(
        hashlib.sha256(path.read_bytes()).hexdigest() == pin["sha256"],
        "different d6 field",
    )
    with np.load(path, allow_pickle=False) as z:
        key, u = str(z["record"]), z["u"]
    require(
        u.shape == (4156, 750) and key == pin["record"] and np.isfinite(u).all(),
        "invalid d6 history",
    )
    np.testing.assert_array_equal(u[:, ~free], data.reshape(4156, 750)[:, ~free])
    return key, u


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("weekly", type=Path)
    cli.add_argument("work", type=Path)
    args = cli.parse_args()
    export(args.weekly, args.work)
