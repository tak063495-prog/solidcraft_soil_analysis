"""Separate slip quadrature from changes in the equilibrium path on two closed P4 faces."""

import argparse
import json
import math
from functools import lru_cache
from pathlib import Path

import map_data
import numpy as np
from passive import project
from resultant import digest, distance
from slip_area import CASES, HERE, RATIO, ROUND_M, classify, patches

ORDERS = (6, 10, 16)
DEPTHS = (4, 6, 8)
LOCAL_ORDER = 4
LIMIT = 0.001


@lru_cache(None)
def quadrature(order):
    """Normalized weights, barycentric coordinates and degree-four Bernstein basis."""
    x, w = np.polynomial.legendre.leggauss(order)
    u, v = np.meshgrid((x + 1) / 2, (x + 1) / 2, indexing="ij")
    weights = (np.outer(w, w) * (1 - u) / 2).ravel()
    coords = np.column_stack([a.ravel() for a in ((1 - u) * (1 - v), u, (1 - u) * v)])
    alpha = map_data.chain.face.base.prev.ALPHA
    coeff = np.array([24 / math.prod(math.factorial(n) for n in a) for a in alpha])
    basis = coeff * np.prod(coords[:, None, :] ** alpha, axis=-1)
    np.testing.assert_allclose(basis.sum(axis=1), 1, rtol=0, atol=2e-15)
    assert np.min(weights) > 0 and abs(weights.sum() - 1) < 1e-14
    return weights, coords, basis


def check_positions(data, root):
    for q in (6, 10):
        _, points, bern = quadrature(q)
        actual = []
        for j in range(2):
            vertices = np.array([[0.0, 0.0], [j, 1 - j], [1.0, 1.0]])
            actual.append(points @ vertices)
            nodes = np.array(data["alpha"]) @ vertices / 4
            np.testing.assert_allclose(
                bern @ root[0] @ nodes, actual[-1], rtol=0, atol=2e-15
            )
        np.testing.assert_allclose(np.vstack(actual), data[f"Q{q}"], rtol=0, atol=2e-15)


def zero_history(basis, jumps, radii, inside):
    """An admissible zero today need not remove previously accumulated slip."""
    zero = inside.copy()
    for jump, radius in zip(jumps[:-1][::-1], radii[:-1][::-1], strict=True):
        if not zero.any():
            break
        zero[zero] = classify(basis[zero], jump, radius)[0]
    return zero


def replay(trace, gain, jumps, radii):
    value = np.zeros((len(trace), 2))
    spread = np.zeros(len(trace))
    for jump, radius in zip(jumps, radii, strict=True):
        value, spread = project(
            trace @ jump, value, spread, gain * radius + ROUND_M, RATIO
        )
    return value, spread


def evaluate(basis, area, order, jumps, radii, update):
    """Replay the entire path at the quadrature points of these patches."""
    weights, _, bern = quadrature(order)
    trace = (bern @ basis).reshape(-1, 15)
    count = len(trace)
    gain = np.sqrt(2) * np.linalg.norm(trace, axis=1) * (1 + 1e-10)
    value, spread = update(trace, gain, jumps, radii)
    values = np.column_stack((value, spread)).reshape(len(basis), len(weights), 3)
    return area * (weights @ values.sum(axis=0)), count


def integrate(root, children, jumps, radii, update=replay):
    """Use each complete leaf at all deeper levels. Track skipped area separately."""
    assert jumps.shape == (len(radii), 2, 15, 3) and len(radii) > 0
    assert np.isfinite(jumps).all() and np.isfinite(radii).all() and np.all(radii >= 0)
    methods = [f"Q{q}" for q in ORDERS] + [f"D{d}" for d in DEPTHS]
    result = {k: np.zeros(3) for k in methods}
    counts = dict.fromkeys(methods, 0)
    skipped = dict.fromkeys(methods, 0.0)
    for path in jumps.transpose(1, 0, 2, 3):
        for q in ORDERS:
            val, count = evaluate(root, 0.5, q, path, radii, update)
            key = f"Q{q}"
            result[key] += val
            counts[key] += count
        basis = root
        total = np.zeros(3)
        points = 0
        covered = omitted = 0.0
        for level in range(max(DEPTHS) + 1):
            unit = 0.5 / 4**level
            assert covered + len(basis) * unit == 0.5
            if len(basis):
                inside, outside, closed = classify(basis, path[-1], radii[-1])
                zero = zero_history(basis, path, radii, inside)
                if outside.any():
                    val, count = evaluate(
                        basis[outside], unit, LOCAL_ORDER, path, radii, update
                    )
                    total += val
                    points += count
                omitted += int(zero.sum()) * unit
                covered += int((outside | zero).sum()) * unit
                pending = ~(outside | zero)
                if level in DEPTHS:
                    assert closed.all()
                basis = basis[pending]
            if level in DEPTHS:
                assert covered + len(basis) * unit == 0.5
                key = f"D{level}"
                result[key] += total
                counts[key] += points
                skipped[key] += omitted
                if len(basis):
                    val, count = evaluate(basis, unit, LOCAL_ORDER, path, radii, update)
                    result[key] += val
                    counts[key] += count
            if level < max(DEPTHS) and len(basis):
                basis = (children @ basis[:, None]).reshape(-1, 15, 15)
    return result, counts, skipped


def comparison(reference, values, count, skipped):
    center = np.array(reference["center_m3"])
    radius = reference["radius_m3"]
    assert radius > 0 and values[2] >= 0 and np.all(np.isfinite(values))
    fixed = distance(center, radius, values[:2])
    # For any admissible path, each pointwise error is bounded by project().
    # Bound the distance numerator by the triangle inequality. The denominator
    # is still the continuum norm, whose radius is independent of the rule.
    lower = np.linalg.norm(center) - radius
    return {
        "points": count,
        "omitted_area_m2": skipped,
        "integral_m3": values[:2].tolist(),
        "propagated_radius_m3": float(values[2]),
        "frozen_min": fixed["relative_min"],
        "frozen_max": fixed["relative_max"],
        "path_max": float((fixed["distance_max_m3"] + values[2]) / lower)
        if lower > 0
        else None,
    }


def summarize(rows):
    summary = {}
    for key in rows[0]["rules"]:
        points = [r["rules"][key]["points"] for r in rows]
        defined = [
            r["rules"][key] for r in rows if r["rules"][key]["frozen_max"] is not None
        ]
        totals = {
            "defined": len(defined),
            "points_max": max(points),
            "points_sum": sum(points),
        }
        for metric in ("frozen_max", "path_max"):
            values = [r[metric] for r in defined]
            totals[metric] = {
                "within": sum(v <= LIMIT for v in values),
                "worst": max(values, default=None),
            }
        summary[key] = totals
    return summary


def run(update=replay):
    if not __debug__:
        raise ValueError("assertions required")
    frames = json.loads(map_data.build())
    root, children = patches()
    check_positions(frames, root)
    sources = {}
    rows = []
    for case in CASES:
        work = HERE / f"{case}-resultant.json"
        for suffix in ("resultant.json", "hinge.npz", "local.json"):
            path = HERE / f"{case}-{suffix}"
            sources[path.name] = digest(path)
        data = frames[case.split("-")[0]]
        jumps = np.array([x["jump"] for x in data])
        radii = np.array([x["radius"] for x in data])
        for i, (frame, reaction) in enumerate(
            zip(data, json.loads(work.read_bytes())["rows"], strict=True)
        ):
            assert frame["step"] == reaction["step"]
            measurements, counts, skipped = integrate(
                root, children, jumps[: i + 1], radii[: i + 1], update
            )
            records = {
                key: comparison(reaction["optimized"], entry, counts[key], skipped[key])
                for key, entry in measurements.items()
            }
            print(case, frame["step"], counts["D8"], flush=True)
            rows.append({"case": case, "step": frame["step"], "rules": records})
    assert len(rows) == 53
    return {
        "sources_sha256": sources,
        "relative_threshold": LIMIT,
        "summary": summarize(rows),
        "rows": rows,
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
        assert json.loads(args.output.read_bytes()) == report
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(report, indent=2, allow_nan=False), file=f)
