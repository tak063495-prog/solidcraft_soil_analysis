"""Compare the same recontact refinement on two separate paths, grouped by contact state."""

import argparse
import math
from pathlib import Path

import numpy as np
from boundary_reaction import dyadic
from graded_comparison import METRICS, PAIRS, gaps
from matched_audit import GRID, HERE, LEVELS, STAGES, audit, read, require, save, sha
from opening_matrix import CAP, verified

INDEX = STAGES.index("recontact")
PHASES = ("all_open", "partial", "closed")
OUT = HERE / "recontact-windows.json"


def status_groups(status):
    require(
        status.shape == (2, 3, GRID, 32) and np.isin(status, [0, 1, 2]).all(),
        "invalid point history",
    )
    # Fix all time windows to the same path's unmodified N1024 solution.
    reference = status[0, -1]
    opened = np.count_nonzero(reference == 0, axis=1)
    masks = dict(
        zip(
            PHASES,
            (opened == 32, (opened > 0) & (opened < 32), opened == 0),
            strict=True,
        )
    )
    require(
        np.all(np.sum(list(masks.values()), axis=0) == 1), "missing contact samples"
    )
    return masks, {
        "open_points": opened.tolist(),
        "samples": {k: int(m.sum()) for k, m in masks.items()},
        "different_from_reference": np.count_nonzero(
            status != reference, axis=(2, 3)
        ).tolist(),
    }


def partition(data, masks, rows):
    require(data.shape[:3] == (2, 3, GRID) and data.size > 0, "invalid field history")
    numerator, unit = dyadic(data.reshape(2, 3, GRID, -1))
    scale = unit**2
    pairs = {}
    for i, pair in enumerate(PAIRS):
        diffs = numerator[:, i] - numerator[:, i + 1]
        per_sample = (diffs * diffs).sum(axis=-1)
        totals = per_sample.sum(axis=1)
        for square, row in zip(totals, rows, strict=True):
            require(
                math.isclose(
                    math.sqrt(square / scale), row[pair + "_norm"], rel_tol=1e-12
                ),
                "different recontact norm",
            )
        require(totals[0] > 0, "zero reference gap")
        groups = {}
        for key, mask in masks.items():
            a, b = per_sample[:, mask].sum(axis=1)
            groups[key] = {
                "before": str(a),
                "after": str(b),
                "relative_contribution": (b - a) / totals[0],
            }
        for item, total in zip(("before", "after"), totals, strict=True):
            require(
                sum(int(g[item]) for g in groups.values()) == total,
                "unbalanced contribution",
            )
        delta = per_sample[1] - per_sample[0]
        pairs[pair] = {
            "denominator_power": scale.bit_length() - 1,
            "groups": groups,
            "total_change": (totals[1] - totals[0]) / totals[0],
            "largest_absolute_sample": int(np.argmax(abs(delta))) + 1
            if np.any(delta)
            else None,
        }
    return pairs


def score(report):
    stats = verified(report)
    levels = list(report["levels"].values())
    peak = max(r["attempts"] for row in levels for r in row["stages"])
    require(
        report["cap"] == CAP and peak <= CAP and all(r["within_cap"] for r in levels),
        "wrong attempt limit",
    )
    passed = stats["passed"] == 154 and stats["common"] == 22
    require(passed is report["passed"], "inconsistent verdict")
    return {
        "common": stats["common"],
        "by_stage": stats["passed"],
        "exceptions": report["verdict"]["exceptions"],
        "passed": passed,
        "attempts": sum(r["attempts"] for r in levels),
        "accepted": sum(r["accepted"] for r in levels),
        "peak": peak,
        "force_ratio": max(
            r["reassembly"]["maxima"]["force_residual_ratio"] for r in levels
        ),
    }


def study(original, changed, partial, *, mid=False):
    require(not (partial and mid), "intermediate floor requires full opening")
    histories = {}
    if partial:
        mode = {"partial_only": "recontact"}
        label = "partial_recontact"
        path = HERE / "partial-factors.json"
        recorded = read(path)["single"][label]
        source = HERE / "partial-12.json"
    else:
        label = "recontact_75_mid" if mid else "recontact_75"
        mode = {label: True}
        path = HERE / ("recontact-75-mid.json" if mid else "recontact-75.json")
        recorded = read(path)
        source = HERE / "opening-75.json"
    result = audit(original, changed, histories=histories, **mode)
    require(
        result == recorded and sha(source) == recorded["reference"], "different trial"
    )
    for entry in result["comparison"].values():
        require(entry["common_prefix"] == GRID * INDEX, "unverified opening field")
    base, trial = read(source), result[label]
    comparison, smaller = gaps(base, trial)

    def grid(name):
        span = slice(INDEX * GRID, (INDEX + 1) * GRID)
        return np.stack(
            [[histories[n][j].grid(name, GRID)[span] for n in LEVELS] for j in (0, 1)]
        )

    masks, contact = status_groups(grid("contact_status"))
    details = {}
    for field in METRICS:
        rows = [r["fields"][field]["by_stage"]["recontact"] for r in (base, trial)]
        details[field] = partition(grid(field), masks, rows)
    stats = score(trial)
    return {
        "opening": trial["opening"],
        "original_sha256": sha(source),
        "trial_source_sha256": sha(path),
        "baseline": score(base),
        "trial": stats,
        "contact": contact,
        "comparison": comparison,
        "by_contact": details,
        "smaller": smaller,
        "candidate": stats["passed"] and smaller == 8,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("partial", "partial_changed", "full", "full_changed"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--output", type=Path, default=OUT)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = {
        "partial": study(args.partial, args.partial_changed, True),
        "full": study(args.full, args.full_changed, False),
    }
    if args.check:
        require(read(args.output) == data, "different window report")
    else:
        save(args.output, data)
    for label, row in data.items():
        print(label, row["contact"]["samples"], row["smaller"], row["candidate"])
