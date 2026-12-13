"""Apply a six-point positive degree-four triangle rule and check its entire slip history."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from blend_frame import history
from budget_tree import MAX, REPORT, TARGET, blocks, load_paths, pack, parts, unpack
from coefficient_gap import PAD
from late_slip import nominal
from sliding_frame import advance, initial
from slip_area import CASES, HERE, ROUND_M, chain, digest
from spatial import LIMIT

TREE = HERE / "budget-tree.json"
TREE_SHA = "34c533476e5ce6ef8a297318d7b2303dd686a8e5604cb5dbbe71054464330458"
RESULT = HERE / "budget-rule.json"
RESULT_SHA = "ad752992f2830533a77adf7948ba27d104dcc8268091aaedc3186a7492e48fc2"


def basis_at(bary):
    alpha = np.asarray(chain.face.base.prev.ALPHA)
    coeff = np.array([24 / math.prod(math.factorial(n) for n in a) for a in alpha])
    return coeff * np.prod(bary[:, None, :] ** alpha, axis=-1)


def positive_rule():
    """Two orbits of (s,s,1-2s) matching the means of e2, e3 and e2²."""

    def terms(s):
        p = 2 * s - 3 * s * s
        q = s * s * (1 - 2 * s)
        dp = 2 - 6 * s
        return np.array([p, q, p * p]), np.array([dp, s * dp, 2 * p * dp])

    args = np.array([0.44, 0.09, 0.67])
    exact = np.array([1 / 4, 1 / 60, 1 / 15])
    for _ in range(8):
        a, b, w = args
        u, du = terms(a)
        v, dv = terms(b)
        residual = w * u + (1 - w) * v - exact
        if np.max(abs(residual)) < 1e-16:
            break
        args -= np.linalg.solve(
            np.column_stack((w * du, (1 - w) * dv, u - v)), residual
        )
    a, b, w = args
    coords = np.array([np.roll([s, s, 1 - 2 * s], k) for s in (a, b) for k in range(3)])
    weights = np.repeat([w / 3, (1 - w) / 3], 3)
    bern = basis_at(coords)
    assert np.min(coords) > 0 and np.min(weights) > 0
    assert (
        np.max(abs(weights @ bern - 1 / 15)) < 2e-15 and abs(weights.sum() - 1) < 2e-15
    )
    return weights, coords, bern


def read_tree(file=TREE):
    if not __debug__:
        raise ValueError("assertions required")
    assert digest(file) == TREE_SHA
    raw = json.loads(file.read_bytes())
    assert raw["reference_sha256"] == digest(REPORT) and raw["max_depth"] == MAX
    assert raw["target"] == TARGET and raw["limit"] == LIMIT and raw["passed"] is False
    assert raw["full_history_relative_upper"] is None
    codes, empty = unpack(raw["leaves"])
    assert pack(codes, empty) == raw["leaves"]
    assert raw["rounds"][-1]["leaves"] == len(codes) and raw["rounds"][-1][
        "active"
    ] == int((~empty).sum())
    return codes, empty


def verify_budget(file=RESULT):
    """Check the saved results without running the 53 histories."""
    codes, empty = read_tree()
    assert digest(file) == RESULT_SHA
    result = json.loads(file.read_bytes())
    assert result["tree_sha256"] == TREE_SHA
    assert result["baseline_sha256"] == digest(REPORT)
    assert result["limit"] == LIMIT and result["passed"] is False
    assert result["full_history_relative_upper"] is None
    _, levels = parts(codes)
    mesh = result["mesh"]
    assert mesh["leaves"] == np.bincount(levels, minlength=MAX + 1).tolist()
    assert mesh["active"] == int((~empty).sum())
    assert mesh["points"] == mesh["active"] * 6
    assert mesh["skipped_m2"] == float((0.5 / 4.0 ** levels[empty]).sum())
    weights, coords, _ = positive_rule()
    np.testing.assert_allclose(weights, result["weights"], rtol=0, atol=1e-14)
    np.testing.assert_allclose(coords, result["barycentric"], rtol=0, atol=1e-14)
    for case, old in json.loads(REPORT.read_bytes())["series"].items():
        new = result["series"][case]
        assert new["previous_points"] == old["mesh"]["points"]
        assert new["reduction"] == 1 - mesh["points"] / new["previous_points"]
        for a, b in zip(old["rows"], new["rows"], strict=True):
            assert a["step"] == b["step"]
            assert a["inside_continuous_prefix"] == b["inside_continuous_prefix"]
            assert b["rule_distance_m3"] <= b["absolute_upper_m3"]
            if b["lower_m3"] > 0:
                assert b["relative_upper"] == b["absolute_upper_m3"] / b["lower_m3"]
                assert b["within"] == (b["relative_upper"] <= LIMIT)
            else:
                assert b["step"] == 829 and b["absolute_upper_m3"] == 0
                assert b["within"] is None and b["relative_upper"] is None
    return result


def six(block, path, radii, rule):
    weights, _, bern = rule
    trace = (bern @ block).reshape(-1, 15)
    gain = np.sqrt(2) * np.linalg.norm(trace, axis=1) * PAD
    state = initial(len(trace))
    output = []
    for jump, radius in zip(path, radii, strict=True):
        state = advance(state, trace @ jump, gain * radius + ROUND_M)
        output.append(
            np.einsum("p,bpi->bi", weights, state[0].reshape(len(block), -1, 2))
        )
    return np.stack(output)


def replay(paths, codes, empty, stop=None):
    rule = positive_rule()
    outputs = [np.zeros((len(r), 8)) for _, r, _ in paths]
    area_sum = 0.0
    for idx, face, basis, area in blocks(codes):
        if stop and stop.exists():
            raise RuntimeError("stop requested")
        area_sum += float(area.sum())
        active = ~empty[idx]
        zero = np.ones(len(idx), dtype=bool)
        for total, (jumps, radii, _) in zip(outputs, paths, strict=True):
            path = jumps[:, face]
            values = history(basis, path, radii, len(radii))
            zero &= np.all(values == 0, axis=(0, 2))
            if not active.any():
                continue
            v = values[:, active]
            q6 = six(basis[active], path, radii, rule)
            q9 = nominal(basis[active], path, radii, len(radii))
            for val in (q6, q9):
                assert np.all(
                    np.linalg.norm(val - v[:, :, :2], axis=2) <= v[:, :, 3] + ROUND_M
                )
            all_values = np.concatenate((v, q6, q9), axis=2)
            total += np.einsum("j,ijk->ik", area[active], all_values)
        assert np.array_equal(zero, empty[idx]), (
            "different support or unjustified omission"
        )
    assert area_sum == 1.0
    return outputs


def record(values, old, baseline):
    center = values[:2]
    gap = float(values[3])
    zero = bool(np.all(values == 0))
    rounding = 0 if zero else ROUND_M
    radius = float((values[2] + gap) * PAD + rounding)
    absolute = 2 * gap * PAD + rounding
    lower = max(0.0, float(np.linalg.norm(center)) - radius)
    for ref in (old, baseline):
        assert np.linalg.norm(center - ref["center_m3"]) <= radius + ref["radius_m3"]
        lower = max(lower, float(np.linalg.norm(ref["center_m3"])) - ref["radius_m3"])
    relative = absolute / lower if lower > 0 else None
    difference = float(np.linalg.norm(values[4:6] - values[6:8]))
    assert difference <= absolute and zero == (old["step"] == 829)
    return {
        "step": old["step"],
        "inside_continuous_prefix": old["inside_continuous_prefix"],
        "center_m3": center.tolist(),
        "radius_m3": radius,
        "gap_m3": gap,
        "spread_m3": float(values[2]),
        "six_m3": values[4:6].tolist(),
        "nine_m3": values[6:8].tolist(),
        "rule_distance_m3": difference,
        "lower_m3": lower,
        "absolute_upper_m3": absolute,
        "relative_upper": relative,
        "within": relative <= LIMIT if relative is not None else None,
    }


def run(stop):
    paths = load_paths()
    codes, empty = read_tree()
    history_values = replay(paths, codes, empty, stop)
    _, levels = parts(codes)
    info = {
        "leaves": np.bincount(levels, minlength=MAX + 1).tolist(),
        "active": int((~empty).sum()),
        "skipped_m2": float((0.5 / 4.0 ** levels[empty]).sum()),
        "points": int((~empty).sum()) * 6,
    }
    previous = json.loads(REPORT.read_bytes())["series"]
    result = {}
    for case, sums in zip(CASES, history_values, strict=True):
        values = []
        ref = json.loads((HERE / f"{case}-resultant.json").read_bytes())
        prior = previous[case]
        for v, old, control in zip(sums, prior["rows"], ref["rows"], strict=True):
            assert old["step"] == control["step"]
            values.append(record(v, old, control["optimized"]))
        defined = [r for r in values if r["relative_upper"] is not None]
        worst = max(defined, key=lambda r: r["relative_upper"])
        before = prior["mesh"]["points"]
        result[case] = {
            "rows": values,
            "previous_points": before,
            "reduction": 1 - info["points"] / before,
        }
        print(
            case,
            info["points"],
            before,
            len(defined),
            sum(v["within"] for v in defined),
            worst["step"],
            worst["relative_upper"],
            flush=True,
        )
    weights, coords, _ = positive_rule()
    return {
        "mesh": info,
        "weights": weights.tolist(),
        "barycentric": coords.tolist(),
        "tree_sha256": TREE_SHA,
        "baseline_sha256": digest(REPORT),
        "limit": LIMIT,
        "series": result,
        "full_history_relative_upper": None,
        "passed": False,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = run(args.output.with_suffix(".stop"))
    if args.check:
        assert json.loads(args.output.read_bytes()) == result
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(result, indent=2, allow_nan=False), file=f)
