"""Check a common adaptive Duffy mesh for the last five locally enclosed positive steps."""

import argparse
import json
from pathlib import Path

import map_data
import numpy as np
from blend_frame import history
from coefficient_gap import PAD
from onset import BATCH, ORDER, controls
from sliding_frame import advance, initial
from slip_area import HERE, ROUND_M, patches
from spatial import LIMIT, quadrature

STEPS = tuple(range(856, 861))
DEPTH = 10
TOL = 1.5e-9


def nominal(basis, path, radii, keep):
    weights, _, bern = quadrature(ORDER)
    assert np.max(abs(weights @ bern - 1 / 15)) < 2e-15
    trace = (bern @ basis).reshape(-1, 15)
    gain = np.sqrt(2) * np.linalg.norm(trace, axis=1) * PAD
    state = initial(len(trace))
    rows = []
    for i, (jump, radius) in enumerate(zip(path, radii, strict=True)):
        state = advance(state, trace @ jump, gain * radius + ROUND_M)
        if i >= len(radii) - keep:
            rows.append(
                np.einsum("p,bpi->bi", weights, state[0].reshape(len(basis), -1, 2))
            )
    return np.stack(rows)


def integrate(jumps, radii, depth, keep, tol, stop=None):
    assert 0 < keep <= len(radii)
    levels = np.broadcast_to(np.asarray(depth), (keep,))
    thresholds = np.broadcast_to(np.asarray(tol), (keep,))
    assert levels.dtype.kind in "iu" and np.all((levels >= 0) & (levels <= 13))
    assert np.all(np.isfinite(thresholds)) and np.all(thresholds > 0)
    depth = int(levels.max())
    root, children = patches()
    total = np.zeros((keep, 4))
    duffy = np.zeros((keep, 2))
    leaves = np.zeros(depth + 1, dtype=int)
    skipped = 0.0
    points = 0
    visited = 0
    for path in jumps.transpose(1, 0, 2, 3):
        stack = [(0, root)]
        while stack:
            if stop and stop.exists():
                raise RuntimeError("stop requested")
            level, block = stack.pop()
            visited += len(block)
            values = history(block, path, radii, keep)
            empty = np.all(values == 0, axis=(0, 2))
            split = np.any(
                (values[:, :, 3] > thresholds[:, None]) & (level < levels[:, None]),
                axis=0,
            )
            used = ~(empty | split)
            unit = 0.5 / 4**level
            skipped += unit * int(empty.sum())
            leaves[level] += int((~split).sum())
            if used.any():
                rows = values[:, used]
                q = nominal(block[used], path, radii, keep)
                assert np.all(
                    np.linalg.norm(q - rows[:, :, :2], axis=2)
                    <= rows[:, :, 3] + ROUND_M
                )
                total += unit * rows.sum(axis=1)
                duffy += unit * q.sum(axis=1)
                points += int(used.sum()) * ORDER**2
            if split.any():
                parts = block[split]
                for start in range(0, len(parts), BATCH // 4):
                    stack.append(
                        (
                            level + 1,
                            (
                                children @ parts[start : start + BATCH // 4, None]
                            ).reshape(-1, 15, 15),
                        )
                    )
    assert sum(n * 4 ** (depth - i) for i, n in enumerate(leaves)) == 2 * 4**depth
    assert 3 * visited == 4 * int(leaves.sum()) - 2
    return (
        total,
        duffy,
        {
            "leaves": leaves.tolist(),
            "omitted_area_m2": skipped,
            "points": points,
            "patches": visited,
        },
    )


def run(stop, depth=DEPTH):
    controls()
    assert 0 <= depth <= DEPTH
    frames = json.loads(map_data.build())["plus"]
    assert [r["step"] for r in frames] == list(range(830, 861))
    ref = json.loads((HERE / "plus-860-resultant.json").read_bytes())["rows"][
        -len(STEPS) :
    ]
    jumps = np.array([r["jump"] for r in frames])
    radii = np.array([r["radius"] for r in frames])
    sums, q, info = integrate(jumps, radii, depth, len(STEPS), TOL, stop)
    print(info, flush=True)
    rows = []
    for step, v, rule, r in zip(STEPS, sums, q, ref, strict=True):
        assert r["step"] == step
        disk = r["optimized"]
        offset = float(np.linalg.norm(v[:2] - disk["center_m3"]))
        radius = float((v[2] + v[3]) * PAD + ROUND_M)
        assert offset <= radius + disk["radius_m3"]
        assert np.linalg.norm(rule - v[:2]) <= v[3] + ROUND_M
        lower = float(
            max(
                0,
                np.linalg.norm(v[:2]) - radius,
                np.linalg.norm(disk["center_m3"]) - disk["radius_m3"],
            )
        )
        absolute = float(2 * v[3] * PAD + ROUND_M)
        relative = absolute / lower if lower > 0 else None
        rows.append(
            {
                "step": step,
                "center_m3": v[:2].tolist(),
                "duffy_m3": rule.tolist(),
                "spread_m3": float(v[2]),
                "gap_m3": float(v[3]),
                "radius_m3": radius,
                "virtual_offset_m3": offset,
                "lower_m3": lower,
                "absolute_upper_m3": absolute,
                "relative_upper": relative,
            }
        )
        print(step, relative, flush=True)
    return {
        "depth": depth,
        "tolerance_m": TOL,
        "order": ORDER,
        "mesh": info,
        "rows": rows,
        "threshold": LIMIT,
        "full_history_relative_upper": None,
        "passed": False,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--depth", type=int, default=DEPTH)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report = run(args.output.with_suffix(".stop"), args.depth)
    if args.check:
        assert report == json.loads(args.output.read_bytes())
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(report, indent=2, allow_nan=False), file=f)
