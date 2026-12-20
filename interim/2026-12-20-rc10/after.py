"""Compare the next mandatory load reached by several independent roots."""

import argparse
import hashlib
import json

from arc import HERE, Path, np, require

# isort: split
from midpoint_paths import MESH, controls


def check(work, exe):
    doc = json.loads((HERE / "roots.json").read_bytes())
    seed = work / "roots.npz"
    require(hashlib.sha256(seed.read_bytes()).hexdigest() == doc["sha256"], "roots")
    with np.load(seed) as z:
        roots = dict(zip(z["ticks"], z["du"], strict=True))
    with np.load(work / "deep.npz") as z:
        start = z["u"][:122]
        target = float(z["progress"][-1, 0])
    rows = {}
    for index in (25, 32, 45):
        path = work / f"from-{index}.npz"
        item, _ = controls.inspect(path, exe, 135, 32, MESH, ordered=True)
        require(
            item["rust"]["increments"] == 124 and item["rust"]["progress"] == target,
            "target",
        )
        with np.load(path) as z:
            np.testing.assert_array_equal(z["u"][:122], start)
            np.testing.assert_array_equal(z["u"][122], start[-1] + roots[index])
            require(z["progress"][122, 0] == doc["load"], "different load")
        rows[str(index)] = {
            "rust": item["rust"],
            "sha256": item["sha256"],
            "max_mm": item["history"][-1][1],
        }
    return rows


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--save", action="store_true")
    args = cli.parse_args()
    rows = check(args.work, args.exe)
    result = HERE / "after.json"
    if args.save:
        with result.open("x", newline="\n") as f:
            json.dump(rows, f, indent=2, allow_nan=False)
            f.write("\n")
    else:
        require(rows == json.loads(result.read_bytes()), "different endpoint")
    print([row["max_mm"] for row in rows.values()])
