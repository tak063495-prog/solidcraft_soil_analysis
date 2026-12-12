"""Assess native fixed rules against two four-way refinements of the P8 surfaces."""

import argparse
import json
from pathlib import Path

import numpy as np
from audit import ACTIVE, TILES, read
from compare_wet_joint_quadrature import (
    LIMIT,
    ORDERS,
    SHIFT_SHA,
    STEPS,
    assess,
    compare,
    read_level,
    references,
    require,
)

NATIVE = Path(__file__).resolve().parent.with_name("2026-12-12-contact-order")


def audit_record(folder, sign, meta, steps, expected):
    info = json.loads((folder / "audit.json").read_bytes())
    require(
        info["files"] == meta["files"]
        and info["solver"] == expected
        and info["sign"] == sign,
        "stale replay",
    )
    counts = np.asarray(info["active_open_stick_slip"])
    require(
        counts.shape == (7, 3)
        and (counts >= 0).all()
        and (counts == np.floor(counts)).all(),
        "invalid active point counts",
    )
    np.testing.assert_array_equal(
        counts.sum(axis=1), np.array(STEPS) * meta["active_points"]
    )
    require(
        info["observations"] == 448
        and info["active_substeps"] == steps[:, 6].sum()
        and info["minimum_endpoint_flow_work"] == steps[:, 7].min(),
        "replay totals changed",
    )
    for key, limit in (
        ("max_replayed_force", 1e-10),
        ("max_force_difference", 1e-12),
        ("max_slip_error_m", 1e-13),
        ("max_signed_integral_error_m3", 1e-13),
    ):
        require(0 <= info[key] < limit, "invalid " + key)


def study(folder):
    base, clock, old = references()
    originals = assess(NATIVE)
    fine = {}
    stamps = {}
    for sign in TILES:
        path = folder / sign
        meta, steps, fine[sign], maximum = read(path, sign, base, clock)
        audit_record(path, sign, meta, steps, maximum)
        stamps[sign] = meta["files"]
    levels = []
    for q, prior in zip(ORDERS, originals["levels"], strict=True):
        meta, data = read_level(NATIVE, q, clock, base)
        require(
            meta["principal_sha256"] == prior["principal_sha256"]
            and prior["order"] == q,
            "order mismatch",
        )
        ratios = {s: compare(data, fine[s]) for s in TILES}
        levels.append(
            {
                "order": q,
                "source": meta["principal_sha256"],
                "both_within_original": prior["both_shifts_within"],
                "both_within_refined": all(r["both_within"] for r in ratios.values()),
                "ratios": ratios,
            }
        )
    return {
        "schema": "wet-column-refined-active/1",
        "threshold": LIMIT,
        "reference_points": ACTIVE,
        "original_sha256": SHIFT_SHA,
        "refined_sha256": stamps,
        "levels": levels,
        "original_vs_refined": {s: compare(old[s], fine[s]) for s in TILES},
        "original_shift": originals["plus_vs_minus"],
        "refined_shift": compare(fine["plus"], fine["minus"]),
        "full_history_relative_upper": None,
        "continuum_certified": False,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    data = study(args.folder)
    with args.output.open("x", newline="\n") as f:
        print(json.dumps(data, indent=2, allow_nan=False), file=f)
    for level in data["levels"]:
        print(
            level["order"], level["both_within_original"], level["both_within_refined"]
        )
