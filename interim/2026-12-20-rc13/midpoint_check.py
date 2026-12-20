"""Compare the prescribed midpoint after the original versus refined prefixes."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-17-beta"))
from controls import inspect, require


def verify(work, exe):
    ref = json.loads((HERE.parent / "2026-12-20-rc10/turning.json").read_bytes())
    path = work / "past-mid.npz"
    base = work / "baseA.npz"
    require(
        hashlib.sha256(base.read_bytes()).hexdigest() == ref["sha256"]["baseA"],
        "changed prefix",
    )
    with np.load(base) as z, np.load(path) as y:
        h = z["progress"][:, 0]
        q = y["progress"][:, 0]
        require(56 < len(q) <= 69 and q[55] == (h[54] + h[55]) / 2, "wrong midpoint")
        np.testing.assert_array_equal(h[:55], q[:55])
        np.testing.assert_array_equal(y["u"][:55], z["u"][:55])
        # The interpolated displacement alone is not an equilibrium check.
        np.testing.assert_array_equal(q[56:], h[55 : len(q) - 1])
        diffs = y["u"][56:] - z["u"][55 : len(q) - 1]
        err = y["u"][55] - (z["u"][54] + z["u"][55]) / 2
        full = np.zeros(len(z["free"]))
        full[z["free"]] = err
        distance = float(np.linalg.norm(full.reshape(-1, 2), axis=1).max() * 1000)
        changes = []
        for step, delta in enumerate(diffs, 56):
            full[z["free"]] = delta
            changes.append(
                [
                    step,
                    float(h[step - 1]),
                    float(np.linalg.norm(full.reshape(-1, 2), axis=1).max() * 1000),
                ]
            )
    result, _ = inspect(path, exe, 135, 16, ref["mesh"], ordered=True)
    result["difference_mm"] = distance
    result["changes"] = changes
    print("midpoint", result["history"][-1], distance, flush=True)
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--save", action="store_true")
    args = cli.parse_args()
    item = verify(args.work, args.exe.resolve())
    out = HERE / "passed.json"
    if args.save:
        with out.open("x", newline="\n") as fp:
            json.dump(item, fp, indent=2, allow_nan=False)
            fp.write("\n")
    else:
        require(item == json.loads(out.read_bytes()), "midpoint changed")
