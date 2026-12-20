"""Solve and replay the subdivided P8 tangential rule through recontact."""

import argparse
import hashlib
import json
import sys

from p8 import HERE, Path, np, require, setup

sys.path.insert(0, str(HERE.parent / "2026-12-20-rc8"))
import cycle

sys.path.insert(0, str(HERE.parent / "2026-12-20-rc9"))
import fine


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(work, side, dense, solve=False):
    state, _ = setup(side, 8, "split")
    g, clock, _, free, h, w, _, _, fixed, _ = state
    ix = cycle.faces(g, side)
    path = work / f"cycle{side}.npz"
    if solve:
        fine.solve(side, path, state=state)
    with np.load(path) as z:
        require(
            str(z["side"]) == side and str(z["depth"]) == "split8" and bool(z["mixed"]),
            "solve",
        )
        field, rows = z["u"], z["report"]
    require(
        field.shape == (4156, 750)
        and rows.shape == (4156, 10)
        and np.isfinite(field).all()
        and np.isfinite(rows).all(),
        "history",
    )
    np.testing.assert_array_equal(field[:, ~free], fixed[:, ~free])
    previous = np.zeros((len(h), 3))
    tau = np.zeros((len(h), 2))
    for j, (u, row, info) in enumerate(zip(field, rows, clock, strict=True), 1):
        err, previous, tau, count, parts, slip = cycle.replay(
            state, u, previous, tau, info, ix
        )
        require(
            0 <= err < 1.0e-10
            and row[0] == j
            and row[1] == info[0]
            and 0 < row[2] <= 20
            and abs(err - row[3]) < 1e-14
            and np.array_equal(count, row[4:7])
            and sum(count) == len(w)
            and parts == row[7]
            and max(abs(slip - row[8:])) < 1e-15,
            "material history",
        )
        if j % 512 == 0:
            print("checked", j, flush=True)
    shear = work / f"split8{side}.npz"
    with np.load(shear) as z:
        delta = float(np.max(abs(z["u"] - field[828:1024])))
        require(delta < 1e-15, "inconsistent shear")
    item = json.loads(
        (HERE.parent / "2026-12-20-rc9" / f"fine-{side}.json").read_bytes()
    )
    src = dense / f"fine{side}.npz"
    require(sha(src) == item["sha256"], "different reference")
    with np.load(src) as z:
        diff = np.max(abs(z["u"] - field), axis=1)
    require(diff.shape == (4156,) and np.isfinite(diff).all(), "reference")
    print(side, max(rows[:, 3]), delta, max(diff), 1 + np.argmax(diff), flush=True)
    return {
        "sha256": sha(path),
        "shear": sha(shear),
        "side": side,
        "points": len(w),
        "reference": sha(src),
        "delta": delta,
        "rows": np.column_stack((rows[:, [0, 1, 3, 4, 5, 6, 7]], diff)).tolist(),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("dense", type=Path)
    cli.add_argument("--solve", action="store_true")
    cli.add_argument("--save", action="store_true")
    args = cli.parse_args()
    data = verify(args.work, args.side, args.dense, args.solve)
    path = HERE / f"whole-{args.side}.json"
    if args.save:
        with path.open("x", newline="\n") as fp:
            json.dump(data, fp, allow_nan=False, separators=(",", ":"))
            fp.write("\n")
    else:
        require(data == json.loads(path.read_bytes()), "different records")
