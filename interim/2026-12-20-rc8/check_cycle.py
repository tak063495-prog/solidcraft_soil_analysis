"""Independently replay full quadrature histories and compare the archived solutions."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from cycle import HERE, faces, problem, replay, require

# isort: split
from active_contact import inspect, sp


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compare(work, depth, side, weekly, mixed=False, *, full_depth5=False):
    stage = depth == 5 and not full_depth5
    path = work / (
        (
            "fine"
            if full_depth5
            else "mixed"
            if mixed
            else "phase5"
            if stage
            else "cycle"
        )
        + side
        + ".npz"
    )
    first, last = (829, 1024) if stage else (1, 4156)
    state = problem(side, depth)
    g, clock, _, free, h, _w, _, _, fixed, _ = state
    indices = faces(g, side) if mixed else None
    with np.load(path, allow_pickle=False) as z:
        require(str(z["side"]) == side and int(z["depth"]) == depth, "different solve")
        require(bool(z.get("mixed", False)) == mixed, "different normal rule")
        u = z["u"]
        require(
            u.shape == (last - first + 1, 750) and np.isfinite(u).all(), "incomplete"
        )
        np.testing.assert_array_equal(u[:, ~free], fixed[first - 1 : last, ~free])
        if stage:
            errors = inspect(u, side, depth)
            np.testing.assert_allclose(errors, z["residual"], rtol=0, atol=1e-14)
            rows = np.column_stack((z["stats"], z["residual"]))
        else:
            rows = z["report"]
            require(rows.shape == (4156, 10), "bad cycle")
            prev = np.zeros((len(h), 3))
            tau = np.zeros((len(h), 2))
            for i, (y, row, meta) in enumerate(zip(u, rows, clock, strict=True), 1):
                gap, prev, tau, counts, parts, ds = replay(
                    state, y, prev, tau, meta, indices
                )
                require(
                    gap < 1e-10
                    and row[0] == i
                    and row[1] == meta[0]
                    and 0 < row[2] <= 20
                    and abs(row[3] - gap) < 1e-14
                    and np.array_equal(row[4:7], counts)
                    and parts == row[7]
                    and max(abs(ds - row[8:])) < 1e-15,
                    "different material history",
                )
                if i % 512 == 0:
                    print("verified", side, i, gap, flush=True)
    if weekly:
        _, _, values, _, _, ix, *_ = sp.chain.sources(g, side)
        key, ref = sp.saved(weekly, side, depth, ix, values, free)
        gap = np.max(abs(u - ref[first - 1 : last]), axis=1)
        print(
            "reference", side, depth, key, gap.max(), gap.argmax() + first, flush=True
        )
    else:
        gap = None
        key = None
    return {
        "sha256": digest(path),
        "rows": rows.tolist(),
        "reference": key,
        "gap_m": gap.tolist() if gap is not None else None,
    }


def check(work, weekly, out, mixed):
    series = {}
    for d in (4,) if mixed else (4, 5):
        for side in ("plus", "minus"):
            slot = str(d) + side
            item = compare(work, d, side, weekly, mixed)
            series[slot] = item
    if out:
        require(weekly is not None, "reference data required")
        with out.open("x", newline="\n") as fp:
            json.dump(series, fp, allow_nan=False, separators=(",", ":"))
            fp.write("\n")
    else:
        stored = json.loads(
            (HERE / ("mixed.json" if mixed else "cycles.json")).read_bytes()
        )
        for key, item in series.items():
            for k in ("rows", "sha256", "gap_m", "reference"):
                if item[k] is not None:
                    require(stored[key][k] == item[k], "different cycle data")
        print("verified", sum(len(item["rows"]) for item in series.values()))


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("work", type=Path)
    cli.add_argument("--weekly", type=Path)
    cli.add_argument("--out", type=Path)
    cli.add_argument("--mixed", action="store_true")
    check(**vars(cli.parse_args()))
