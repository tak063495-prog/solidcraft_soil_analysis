"""Measure the second uniform refinement against all earlier finite solves."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from audit import TILES, read
from compare import (
    NATIVE,
    ORDERS,
    audit_record,
    compare,
    read_level,
    references,
    require,
    study,
)
from response import partition

HERE = Path(__file__).resolve().parent


def effect(first, second, fixed, sign, source):
    require(
        fixed["sign"] == sign
        and fixed["points"] == 42560
        and fixed["history_sha256"] == source,
        "wrong fixed path",
    )
    require(
        type(fixed["partitions"]) is int and fixed["partitions"] >= 4156 * 42560,
        "short fixed replay",
    )
    a = first["signed_area_integral"]
    b = np.array(fixed["signed_area_integral"])
    c = second["signed_area_integral"]
    require(
        b.shape == (448, 3) and np.isfinite(b).all() and np.all(b[:, 2] == 0.0),
        "invalid tangential integral",
    )
    return {
        "total": partition(a, b, c),
        "by_stage": [
            partition(a[i : i + 64], b[i : i + 64], c[i : i + 64])
            for i in range(0, 448, 64)
        ],
    }


def series(folder):
    base, clock, original = references()
    earlier = study(HERE)
    data = {}
    sides = {}
    for sign in TILES:
        previous, _, first, _ = read(HERE / sign, sign, base, clock)
        meta, steps, second, maximum = read(folder / sign, sign, base, clock, 2)
        audit_record(folder / sign, sign, meta, steps, maximum)
        fixed = (folder / f"fixed-{sign}.json").read_bytes().replace(b"\r\n", b"\n")
        effects = effect(
            first, second, json.loads(fixed), sign, previous["files"]["kinematics.npz"]
        )
        sides[sign] = {
            "files": meta["files"],
            "fixed_history_sha256": hashlib.sha256(fixed).hexdigest(),
            "original_vs_second": compare(original[sign], second),
            "first_vs_second": compare(first, second),
            "response": effects,
        }
        data[sign] = second
    levels = []
    for q, row in zip(ORDERS, earlier["levels"], strict=True):
        meta, current = read_level(NATIVE, q, clock, base)
        require(
            q == row["order"] and meta["principal_sha256"] == row["source"],
            "native history changed",
        )
        ratios = {s: compare(current, data[s]) for s in TILES}
        flags = [
            row["both_within_original"],
            row["both_within_refined"],
            all(v["both_within"] for v in ratios.values()),
        ]
        levels.append(
            {
                "order": q,
                "both_signs_by_level": flags,
                "all_six_within": all(flags),
                "ratios": ratios,
            }
        )
    return {
        "schema": "wet-column-three-tilings/1",
        "threshold": earlier["threshold"],
        "point_counts": [2660, 10640, 42560],
        "sides": sides,
        "levels": levels,
        "second_shift": compare(data["plus"], data["minus"]),
        "continuum_certified": False,
        "full_history_relative_upper": None,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    result = series(args.folder)
    with args.output.open("x", newline="\n") as f:
        print(json.dumps(result, indent=2, allow_nan=False), file=f)
    for row in result["levels"]:
        print(row["order"], row["both_signs_by_level"])
