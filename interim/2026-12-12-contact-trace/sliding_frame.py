"""Propagate a transverse error bound and reset the radial error on guaranteed sliding."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from passive import project
from spatial import HERE, RATIO, ROUND_M, digest, run, summarize

SOURCE = HERE / "spatial.json"


def initial(count):
    slip = np.zeros((count, 2))
    axes = slip.copy()
    axes[:, 0] = 1.0
    return slip, np.zeros(count), axes, np.zeros(count)


def advance(state, jump, trace):
    slip, prior, axes, cross = state
    value, bound = project(jump, slip, prior, trace, RATIO)
    d = jump[:, :2] - slip
    length = np.linalg.norm(d, axis=1)
    limit = -RATIO * jump[:, 2]
    delta = math.hypot(1, RATIO) * trace
    spread = prior + delta + ROUND_M
    moving = length > limit + spread
    if not moving.any():
        return value, bound, axes, bound.copy()
    direction = axes.copy()
    direction[moving] = d[moving] / length[moving, None]
    dot = np.sum(direction * axes, axis=1)
    det = direction[:, 0] * axes[:, 1] - direction[:, 1] * axes[:, 0]
    # Rotate the previous enclosure into the current trial frame.
    old_cross = np.minimum(prior, abs(dot) * cross + abs(det) * prior + ROUND_M)
    # In sliding the new perpendicular error is a convex combination of
    # the trace and old slip errors in the new perpendicular direction.
    transverse = np.maximum(trace, old_cross) + ROUND_M
    # A disk of radius B+T around d subtends a half-angle <= arcsin((B+T)/L).
    # Here 1-cos(angle) <= sin(angle)^2, as the entire disk is forward.
    ratio = np.divide(prior + trace, length, out=np.zeros_like(length), where=moving)
    assert np.all(ratio[moving] < 1)
    radial = delta + (limit + RATIO * trace) * ratio**2 + ROUND_M
    candidate = np.hypot(radial, transverse) * (1 + 1e-12)
    bound[moving] = np.minimum(bound[moving], candidate[moving])
    new_cross = bound.copy()
    new_cross[moving] = np.minimum(bound[moving], transverse[moving] * (1 + 1e-12))
    return value, bound, direction, new_cross


def replay_frame(trace, gain, jumps, radii):
    state = initial(len(trace))
    for jump, radius in zip(jumps, radii, strict=True):
        state = advance(state, trace @ jump, gain * radius + ROUND_M)
    return state[:2]


def compare(before, after):
    assert before["sources_sha256"] == after["sources_sha256"]
    assert before["relative_threshold"] == after["relative_threshold"]
    assert summarize(before["rows"]) == before["summary"]
    rows = []
    for a, b in zip(before["rows"], after["rows"], strict=True):
        assert a["case"] == b["case"] and a["step"] == b["step"]
        assert a["rules"].keys() == b["rules"].keys()
        rules = {}
        for name, old in a["rules"].items():
            new = b["rules"][name]
            for key in (
                "points",
                "omitted_area_m2",
                "integral_m3",
                "frozen_min",
                "frozen_max",
            ):
                assert old[key] == new[key], key
            assert 0 <= new["propagated_radius_m3"] <= old["propagated_radius_m3"]
            if old["path_max"] is None:
                assert new["path_max"] is None
            else:
                assert new["frozen_max"] <= new["path_max"] <= old["path_max"]
            rules[name] = {k: new[k] for k in ("propagated_radius_m3", "path_max")}
        rows.append({"case": a["case"], "step": a["step"], "rules": rules})
    return {
        "spatial_sha256": digest(SOURCE),
        "summary": after["summary"],
        "rows": rows,
        "full_history_relative_upper": None,
        "passed": False,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = compare(json.loads(SOURCE.read_bytes()), run(replay_frame))
    if args.check:
        assert json.loads(args.output.read_bytes()) == data
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(data, indent=2, allow_nan=False), file=f)
