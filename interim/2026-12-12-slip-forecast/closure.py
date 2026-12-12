"""Resolve the return-window slip difference on the accepted piecewise-linear paths.

The estimated closure is an event of the local interpolant, not an additional
equilibrium solution. Each comparison uses one generation of observed histories.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
KN, KT, MU = 1e6, 2e5, 0.3
PARTS = 8
norm = np.linalg.norm


def check(ok, message):
    if not ok:
        raise ValueError(message)


def replay(rows):
    """One +z contact, first opening followed by continuous closure and sliding."""
    time = np.array([x["t"] for x in rows])
    jump = np.array([x["jump_m"] for x in rows])
    traction = np.array([x["traction_kpa"] for x in rows])
    slip = np.array([x["slip_m"] for x in rows])
    accumulated = np.array([x["accumulated_m"] for x in rows])
    check(len(time) >= 2 and np.all(np.diff(time) > 0), "progress")
    check(
        np.isfinite(np.column_stack((time, jump, traction, slip, accumulated))).all(),
        "nonfinite history",
    )
    check(
        np.all(np.linalg.norm(np.diff(jump, axis=0), axis=1) < 5e-5)
        and min(accumulated) > 0,
        "expected eight substeps",
    )
    closed = jump[:, 2] < 0
    k = int(np.argmax(closed))
    check(
        k > 0 and closed[k:].all() and np.all(jump[:k, 2] > 0),
        "single recontact required",
    )
    check(
        [x["status"] for x in rows] == ["open"] * k + ["slip"] * (len(rows) - k),
        "open then slip required",
    )
    f = jump[k - 1, 2] / (jump[k - 1, 2] - jump[k, 2])
    at = time[k - 1] + f * (time[k] - time[k - 1])
    start = jump[k - 1, :2] + f * (jump[k, :2] - jump[k - 1, :2])
    end = jump[-1, :2]
    elastic = np.zeros(2)
    plastic = np.zeros(2)
    loss = arc = length = 0.0
    worst = np.zeros(3)
    for i in range(len(rows)):
        if i:
            a, b = jump[i - 1 : i + 1]
            left = a
            for j in range(1, PARTS + 1):
                right = a + (b - a) * (j / PARTS) if j < PARTS else b
                if right[2] < 0:
                    fraction = -right[2] / (left[2] - right[2]) if left[2] > 0 else 1.0
                    dx = fraction * (right - left)[:2]
                    trial = elastic + dx
                    limit = MU * KN * (-right[2]) / KT
                    magnitude = norm(trial)
                    check(magnitude > limit, "non-sliding closed substep")
                    length += norm(dx)
                    loss += norm(elastic) + norm(dx) - magnitude
                    elastic = (limit / magnitude) * trial
                    plastic += trial - elastic
                    arc += magnitude - limit
                left = right
        q = np.r_[KT * elastic, KN * min(0.0, jump[i, 2])]
        worst = np.maximum(
            worst,
            [
                norm(q - traction[i]),
                norm(np.r_[plastic, 0.0] - (slip[i] - slip[0])),
                abs(arc - (accumulated[i] - accumulated[0])),
            ],
        )
    check(np.all(worst < [1e-11, 1e-17, 1e-17]), "material history disagreement")
    chord = norm(end - start)
    check(
        chord > 0 and length >= chord - 1e-17 and loss >= -1e-17,
        "invalid path geometry",
    )
    np.testing.assert_allclose(length - loss - norm(elastic), arc, atol=1e-17, rtol=0)
    np.testing.assert_allclose(end - start - elastic, plastic, atol=1e-17, rtol=0)
    return {
        "bracket": time[k - 1 : k + 1].tolist(),
        "interpolated_contact": float(at),
        "start_m": start.tolist(),
        "end_m": end.tolist(),
        "elastic_m": elastic.tolist(),
        "chord_m": float(chord),
        "curvature_excess_m": float(length - chord),
        "alignment_loss_m": float(loss),
        "elastic_length_m": float(norm(elastic)),
        "arc_m": float(accumulated[-1] - accumulated[0]),
        "max_traction_error_kpa": float(worst[0]),
        "max_slip_error_m": float(worst[1]),
        "max_arc_error_m": float(worst[2]),
    }


def difference(paths, results):
    """Symmetric split using both piecewise-linear jumps at the same progress."""
    a, b = results
    mid = 0.5 * (a["interpolated_contact"] + b["interpolated_contact"])
    x = []
    for rows in paths:
        times = [r["t"] for r in rows]
        check(times[0] <= mid <= times[-1], "out of range")
        x.append(
            np.array(
                [
                    np.interp(mid, times, c)
                    for c in np.array([r["jump_m"][:2] for r in rows]).T
                ]
            )
        )
    delta = lambda key: np.subtract(a[key], b[key])

    def unit(row):
        return np.array(row["elastic_m"]) / row["elastic_length_m"]

    ua, ub = unit(a), unit(b)
    pieces = {
        "closure_time": (x[0] - a["start_m"]) - (x[1] - b["start_m"]),
        "closure_position_at_common_time": x[1] - x[0],
        "end": delta("end_m"),
        "elastic_length": -0.5 * (ua + ub) * delta("elastic_length_m"),
        "elastic_direction": -0.5
        * (a["elastic_length_m"] + b["elastic_length_m"])
        * (ua - ub),
    }
    net = [np.subtract(p[-1]["slip_m"], p[0]["slip_m"])[:2] for p in paths]
    np.testing.assert_allclose(
        sum(pieces.values()), net[0] - net[1], rtol=0, atol=2e-17
    )
    v = [np.subtract(r["end_m"], r["start_m"]) for r in results]
    direction = sum(v) / (a["chord_m"] + b["chord_m"])
    scalar = {
        k: float(direction @ pieces[k])
        for k in ("closure_time", "closure_position_at_common_time", "end")
    }
    scalar.update(
        curvature_excess=delta("curvature_excess_m"),
        elastic_length=-delta("elastic_length_m"),
        alignment_loss=-delta("alignment_loss_m"),
    )
    np.testing.assert_allclose(sum(scalar.values()), delta("arc_m"), rtol=0, atol=2e-17)
    return {
        "common_progress": mid,
        "inside_both_brackets": all(
            r["bracket"][0] <= mid <= r["bracket"][1] for r in results
        ),
        "arc_difference_m": delta("arc_m"),
        "arc_terms_m": scalar,
        "net_terms_m": {k: v.tolist() for k, v in pieces.items()},
    }


def dot_range(left, right):
    """Extrema of the scalar product of two affine vectors on [0,1]."""
    a, b = left
    da, db = right - left
    linear = da @ b + a @ db
    quadratic = da @ db
    check(np.isfinite([a @ b, linear, quadratic]).all(), "nonfinite polynomial")
    x = [0.0, 1.0]
    if quadratic != 0.0 and abs(linear) < 2 * abs(quadratic):
        turning = -linear / (2 * quadratic)
        if 0.0 < turning < 1.0:
            x.append(float(turning))
    y = [float((a + t * da) @ (b + t * db)) for t in x]
    return {"coordinates": x, "values": y, "minimum": min(y), "maximum": max(y)}


def common_bracket(paths, results, gaps):
    # Use a single matching progress for all three levels. The relative
    # time term is affine over the intersection of the closure brackets.
    left = max(r["bracket"][0] for r in results)
    right = min(r["bracket"][1] for r in results)
    check(left < right, "no shared interpolation interval")
    offsets = []
    for t in (left, right):
        delta = []
        for path, r in zip(paths, results, strict=True):
            lo, hi = r["bracket"]
            points = {p["t"]: np.array(p["jump_m"][:2]) for p in path}
            rate = (points[hi] - points[lo]) / (hi - lo)
            delta.append((t - r["interpolated_contact"]) * rate)
        offsets.append(-np.diff(delta, axis=0))
    return {
        "progress": [left, right],
        "time_only_m2": dot_range(gaps[:, 0] + offsets[0], gaps[:, 0] + offsets[1]),
        "without_time_m2": dot_range(gaps[:, 1] - offsets[0], gaps[:, 1] - offsets[1]),
    }


def analyze(files):
    records = [json.loads(f.read_bytes()) for f in files]
    levels = [r["level"] for r in records]
    check(levels in [[256, 512], [256, 512, 1024]], "levels out of order")
    paths = [r["window"] for r in records]
    for r, p in zip(records, paths, strict=True):
        check(
            r["point"] == 10 and r["source_sha256"] == records[0]["source_sha256"],
            "point or source changed",
        )
        check(
            p[0]["t"] == 78 / 256
            and p[-1]["t"] == 79 / 256
            and all(a["endpoint"] == (j % 2 == 0) for j, a in enumerate(p)),
            "wrong interval",
        )
    results = [replay(p) for p in paths]
    pairs = [
        difference(paths[i : i + 2], results[i : i + 2])
        for i in range(len(results) - 1)
    ]
    dot = None
    if len(pairs) == 2:
        gaps = -np.diff(
            np.array([[p[i]["slip_m"][:2] for i in (0, -1)] for p in paths]), axis=0
        )
        before, after = (gaps[0] * gaps[1]).sum(axis=1)
        mean = gaps.mean(axis=1)[::-1]
        terms = {
            key: np.array([p["net_terms_m"][key] for p in pairs])
            for key in pairs[0]["net_terms_m"]
        }
        contributions = {key: float((v * mean).sum()) for key, v in terms.items()}
        np.testing.assert_allclose(
            before + sum(contributions.values()), after, rtol=0, atol=1e-25
        )
        dot = {
            "before": before,
            "after": after,
            "change": contributions,
            "matching_sensitivity": common_bracket(paths, results, gaps),
        }
    return {
        "levels": levels,
        "sha256": [
            hashlib.sha256(f.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            for f in files
        ],
        "recontact": results,
        "differences": pairs,
        "dot_m2": dot,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("inputs", type=Path, nargs="+")
    args = cli.parse_args()
    result = analyze(args.inputs)
    with args.output.open("x", newline="\n") as out:
        print(json.dumps(result, allow_nan=False, indent=2), file=out)
