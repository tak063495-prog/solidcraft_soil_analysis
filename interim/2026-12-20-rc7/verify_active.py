"""Rebuild slip bounds on independently solved displacements and verify full Duffy forces."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from active_contact import inspect, require, sp


def check(parent, path, side, depth, last):
    with np.load(path, allow_pickle=False) as z:
        data, stats = z["u"], z["stats"]
        require(int(z["depth"]) == depth and str(z["side"]) == side, "different solve")
        require(len(data) == last - 828 and stats.shape == (len(data), 4), "wrong path")
        ratios = inspect(data, side, depth)
        np.testing.assert_array_equal(z["residual"], ratios)
    size = 72 * 4**depth
    for j, (index, it, points, used) in enumerate(stats, 829):
        require(
            index == j
            and 0 < it <= 16
            and 0 <= points <= size
            and points % 36 == 0
            and points <= used <= points * it
            and used % 36 == 0,
            "invalid counts",
        )
    c = sp.chain
    history, head = sp.chain_to(last)
    g = c.geometry()
    _, _, values, ids, other, ix, *_ = c.sources(g, side)
    free = np.isnan(g.constraint)
    key, base = sp.saved(parent, side, 6, ix, values, free)
    if depth in (4, 5):
        saved_key, saved = sp.saved(parent, side, depth, ix, values, free)
        mismatch = float(np.max(abs(data - saved[828:last])))
        print("comparison", side, mismatch, flush=True)
    else:
        saved_key = mismatch = None
    fields = {}
    weights = sp.restrictions()
    layout = ids, other, ix
    for j, y in enumerate(data, 829):
        v = base[j - 1]
        rad = 0
        if j >= 830:
            row = history[j]["sides"][side]
            require(j == 830 or row["record"] == key, "different archive")
            v, _ = c.move(v, free, row["correction"])
            rad = row["corrected_error_upper"]
        fields[j] = sp.boxes(sp.centers(y, layout), sp.centers(v, layout), rad, weights)
    rows = []
    for first, end, level in (
        (830, 830, 11),
        (831, 832, 10),
        (833, 840, 8),
        (841, last, 7),
    ):
        for row in sp.band(fields, first, end, level):
            rows.append(sp.refine(fields, row))
        print(side, first, end, max(x["field"]["upper_ppb"] for x in rows), flush=True)
    return {
        "side": side,
        "depth": depth,
        "chain": head,
        "base": key,
        "prior": saved_key,
        "peak_difference_m": mismatch,
        "hash": hashlib.sha256(path.read_bytes()).hexdigest(),
        "last": last,
        "stats": stats.tolist(),
        "residual": ratios,
        "steps": rows,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("path", type=Path)
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("--last", type=int, default=876)
    cli.add_argument("--depth", type=int, default=4)
    cli.add_argument("--out", type=Path, required=True)
    options = vars(cli.parse_args())
    out = options.pop("out")
    result = check(**options)
    with out.open("x", newline="\n") as fp:
        json.dump(result, fp, allow_nan=False, indent=2)
        fp.write("\n")
