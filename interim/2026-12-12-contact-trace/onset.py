"""Measure slip integral enclosures on the two sides of incipient sliding."""

import argparse
import json
from pathlib import Path

import map_data
import numpy as np
from coefficient_gap import PAD, history
from sliding_frame import replay_frame
from slip_area import CASES, HERE, ROUND_M, digest, patches
from spatial import LIMIT, quadrature

MAX_DEPTH = 13
ORDER = 3
TOLERANCE = 2e-11
BATCH = 2048


def evaluate(basis, jumps, radii):
    """Independent nominal Duffy check using the actual history at every point."""
    weights, _, bern = quadrature(ORDER)
    assert np.max(abs(weights @ bern - 1 / 15)) < 2e-15
    rows = (bern @ basis).reshape(-1, 15)
    gain = np.sqrt(2) * np.linalg.norm(rows, axis=1) * PAD
    slip, _ = replay_frame(rows, gain, jumps, radii)
    return np.einsum("p,bpi->bi", weights, slip.reshape(len(basis), -1, 2))


def integrate(jumps, radii, depth=MAX_DEPTH, tolerance=TOLERANCE, *, on_leaf=None):
    assert 0 <= depth <= MAX_DEPTH and tolerance > 0
    root, children = patches()
    center = np.zeros(2)
    duffy = np.zeros(2)
    spread = gap = zero = 0.0
    visited = points = units = 0
    leaves = np.zeros(depth + 1, dtype=int)
    for face, path in enumerate(jumps.transpose(1, 0, 2, 3)):
        stack = [(0, root)]
        while stack:
            level, block = stack.pop()
            visited += len(block)
            means, bounds, errors = history(block, path, radii)
            empty = (bounds == 0) & (errors == 0) & np.all(means == 0, axis=1)
            refine = (errors > tolerance) & (level < depth)
            leaf = ~refine
            compute = leaf & ~empty
            unit = 0.5 / 4**level
            leaves[level] += int(leaf.sum())
            units += int(leaf.sum()) * 4 ** (depth - level)
            zero += unit * int(empty.sum())
            if compute.any():
                if on_leaf is not None:
                    on_leaf(face, block[compute], unit)
                q = evaluate(block[compute], path, radii)
                delta = np.linalg.norm(q - means[compute], axis=1)
                assert np.all(delta <= errors[compute] + ROUND_M)
                center += unit * means[compute].sum(axis=0)
                duffy += unit * q.sum(axis=0)
                points += len(q) * ORDER**2
                spread += unit * bounds[compute].sum()
                gap += unit * errors[compute].sum()
            if refine.any():
                selected = block[refine]
                for start in range(0, len(selected), BATCH // 4):
                    group = selected[start : start + BATCH // 4]
                    stack.append(
                        (level + 1, (children @ group[:, None]).reshape(-1, 15, 15))
                    )
    assert units == 2 * 4**depth
    assert 3 * visited == 4 * int(leaves.sum()) - 2
    # The nonzero-support bound covers all leaves except exact zero histories.
    rounding = (1 - zero) * ROUND_M
    radius = float((spread + gap) * PAD + rounding)
    same_path = float(2 * gap * PAD + rounding)
    assert np.linalg.norm(duffy - center) <= gap + rounding
    lower = float(np.linalg.norm(center) - radius)
    return {
        "center_m3": center.tolist(),
        "radius_m3": radius,
        "spread_m3": float(spread),
        "gap_m3": float(gap),
        "rounding_m3": rounding,
        "duffy_m3": duffy.tolist(),
        "lower_m3": max(0.0, lower),
        "same_path_absolute_m3": same_path,
        "same_path_relative": same_path / lower if lower > 0 else None,
        "omitted_area_m2": zero,
        "leaves": leaves.tolist(),
        "patches": visited,
        "points": points,
    }


def compare(disk, rule, path):
    gap = np.linalg.norm(np.array(disk["center_m3"]) - rule["integral_m3"])
    radius = disk["radius_m3"]
    denominator = disk["lower_m3"]
    extra = path["propagated_radius_m3"]
    assert 0 <= extra <= rule["propagated_radius_m3"]
    if denominator == 0:
        return {
            "frozen_max": None,
            "frozen_min": None,
            "path_max": None,
            "path_min": None,
        }
    upper = np.linalg.norm(disk["center_m3"]) + radius
    return {
        "frozen_max": float((gap + radius) / denominator),
        "frozen_min": float(max(0, gap - radius) / upper),
        "path_max": float((gap + radius + extra) / denominator),
        "path_min": float(max(0, gap - radius - extra) / upper),
    }


SPATIAL = "6032c52e6ca0d6f090fbefbe36aae60d4eab8019e3556af36cd35fa2adc59e79"
SLIDING = "b1ff4b337c7ba0f621c44e51ba53a07c9a0e724b584979b0f7dfa5661c3e772a"


def controls():
    if not __debug__:
        raise ValueError("assertions required")
    assert digest(HERE / "spatial.json") == SPATIAL
    assert digest(HERE / "sliding-frame.json") == SLIDING
    spatial = json.loads((HERE / "spatial.json").read_bytes())
    sliding = json.loads((HERE / "sliding-frame.json").read_bytes())
    assert (
        sliding["spatial_sha256"] == SPATIAL and spatial["relative_threshold"] == LIMIT
    )
    for fname, sha in spatial["sources_sha256"].items():
        assert digest(HERE / fname) == sha
    return spatial, sliding


def run():
    spatial, sliding = controls()
    stored = {}
    for rule, tracked in zip(spatial["rows"], sliding["rows"], strict=True):
        key = rule["case"], rule["step"]
        assert key == (tracked["case"], tracked["step"]) and key not in stored
        stored[key] = (rule["rules"], tracked["rules"])
    frames = json.loads(map_data.build())
    result = []
    for case in CASES:
        data = frames[case.split("-")[0]]
        integrated = json.loads((HERE / f"{case}-resultant.json").read_bytes())
        jumps = np.array([r["jump"] for r in data])
        radii = np.array([r["radius"] for r in data])
        for i, (frame, prior) in enumerate(zip(data, integrated["rows"], strict=True)):
            step = frame["step"]
            if step > 833:
                break
            assert step == prior["step"] and step == i + (
                829 if case == "minus" else 830
            )
            disk = integrate(jumps[: i + 1], radii[: i + 1])
            baseline = prior["optimized"]
            offset = np.linalg.norm(np.array(disk["center_m3"]) - baseline["center_m3"])
            assert offset <= disk["radius_m3"] + baseline["radius_m3"]
            rules, tracked = stored[case, step]
            table = {k: compare(disk, row, tracked[k]) for k, row in rules.items()}
            result.append(
                {
                    "case": case,
                    "step": step,
                    "disk": disk,
                    "rules": table,
                    "virtual_offset_m3": float(offset),
                    "virtual_radius_m3": baseline["radius_m3"],
                }
            )
            print(
                case,
                step,
                disk["points"],
                disk["same_path_relative"],
                table["D8"]["path_max"],
                flush=True,
            )
    assert len(result) == 9
    return {
        "spatial_sha256": SPATIAL,
        "sliding_sha256": SLIDING,
        "max_depth": MAX_DEPTH,
        "tolerance_m": TOLERANCE,
        "order": ORDER,
        "threshold": LIMIT,
        "rows": result,
        "full_history_relative_upper": None,
        "passed": False,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report = run()
    if args.check:
        assert report == json.loads(args.output.read_bytes())
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(report, indent=2, allow_nan=False), file=f)
