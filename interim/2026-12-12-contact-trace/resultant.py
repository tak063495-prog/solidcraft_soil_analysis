"""Bound the continuous slip integral from virtual work on the two interface sides."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from local_history import CASES, HERE, verify
from nominal import mass
from pair_distance import P8
from trace_bound import chain


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def operators(red, kt, kn):
    """Return all-stick rows and the signed tangential jump at each paired node."""
    free = red.free
    ix = np.full(free.size, -1)
    ix[free] = np.arange(free.sum())
    pairs = np.unique(np.concatenate([ids.T for _, _, ids, *_ in red.blocks]), axis=0)
    assert pairs.shape == (25, 2) and np.unique(pairs).size == 50
    jump = np.zeros((50, int(free.sum())))
    for i, (a, b) in enumerate(pairs):
        for c in (0, 1):
            left, right = ix[3 * a + c], ix[3 * b + c]
            assert min(left, right) >= 0
            jump[2 * i + c, left] = -1
            jump[2 * i + c, right] = 1
    # Independent parent-face integration, with both physical triangles of area 1/2.
    shape = chain.face.base.prev.transform(
        np.array([[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]])
    )[0]
    gram = 0.5 * shape.T @ mass() @ shape
    K = red.g.k[free].copy()
    assert len(red.blocks) == 2
    for _, _, ids, sign, child, *_ in red.blocks:
        assert sign == 1
        np.testing.assert_allclose(
            gram, child.sum(0).reshape(15, 15), rtol=0, atol=1e-13
        )
        for c, k in enumerate((kt, kt, kn)):
            for i, left in enumerate(ids):
                ia = ix[3 * left + c]
                assert min(ia) >= 0
                for j, right in enumerate(ids):
                    K[np.ix_(ia, 3 * right + c)] += (1 if i == j else -1) * k * gram
    return K, jump


def virtual_tests(K, B):
    """Minimize ||T K||_F subject to T B' = [I I ...], then enforce exact jumps."""
    target = np.tile(np.eye(2), (1, len(B) // 2))
    np.testing.assert_array_equal(B @ B.T, 2 * np.eye(len(B)))
    basic = target @ B / 2
    # If W=T K, solve W (K^-1 B') = target with minimum-norm W.
    response = np.linalg.solve(K, B.T)
    W, _, rank, _ = np.linalg.lstsq(response.T, target.T, rcond=None)
    assert rank == len(B)
    estimate = np.linalg.solve(K.T, W).T
    np.testing.assert_allclose(estimate @ B.T, target, rtol=0, atol=1e-9)
    scale = 2**40
    assert np.max(abs(estimate)) < 100
    ticks = np.rint(estimate * scale).astype(np.int64)
    for i, row in enumerate(B):
        (a,) = np.flatnonzero(row == -1)
        (b,) = np.flatnonzero(row == 1)
        ticks[:, b] = ticks[:, a] + target[:, i].astype(np.int64) * scale
    assert np.max(abs(ticks)) < 2**52
    refined = ticks / scale
    for T in (basic, refined):
        np.testing.assert_array_equal(T @ B.T, target)
    assert np.linalg.norm(refined @ K) <= np.linalg.norm(basic @ K)
    return basic, refined


def operator_bounds(T, K, free, kt):
    # Two outputs. Obtain the larger eigenvalue of the 2x2 row Gram matrix.
    W = T @ K[:, free] / kt
    gram = W @ W.T
    value = (gram.trace() + math.hypot(gram[0, 0] - gram[1, 1], 2 * gram[0, 1])) / 2
    norm = float(np.linalg.norm(T)) * (1 + 1e-10)
    gain = math.sqrt(value) + 1e-9 * norm * np.linalg.norm(K) / kt
    return {"test_norm": norm, "gain": float(gain)}


def balance(T, constants, K, f, u, kt, row):
    center = T @ (K @ u + f) / kt
    # Keep the force floor and a separate allowance for evaluating the functional.
    scale = 1 + np.linalg.norm(np.abs(K) @ np.abs(u) + np.abs(f))
    guard = (row["force_guard_kn"] + 8192 * np.finfo(float).eps * scale) * constants[
        "test_norm"
    ] / kt + 1e-15
    radius = constants["gain"] * row["local_radius_m"] + guard
    return {
        "center_m3": center.tolist(),
        "rounding_m3": float(guard),
        "radius_m3": float(radius),
    }


def distance(center, radius, reference):
    z = np.linalg.norm(center)
    d = np.linalg.norm(center - reference)
    lower = max(0.0, d - radius)
    upper = d + radius
    return {
        "distance_min_m3": float(lower),
        "distance_max_m3": float(upper),
        "relative_min": float(lower / (z + radius)),
        "relative_max": float(upper / (z - radius)) if z > radius else None,
    }


def observable(label):
    if not __debug__:
        raise ValueError("assertions required")
    local = HERE / f"{label}-local.json"
    source = json.loads(local.read_bytes())
    rows = verify(source)
    sign = source["sign"]
    samples = HERE / f"{label}-moments.json"
    reconstructed = json.loads(samples.read_bytes())
    assert reconstructed["case"] == label and reconstructed["local_sha256"] == digest(
        local
    )
    moments = {r["step"]: r for r in reconstructed["records"]}
    _, reducers, _, law, data = chain.face.setup(sign)
    kt = law["tangential_stiffness_kpa_m"]
    kn = law["normal_stiffness_kpa_m"]
    assert kt == 200000 and kn == 1000000
    red = reducers[0]
    free = red.free
    K, B = operators(red, kt, kn)
    tests = virtual_tests(K[:, free], B)
    bounds = [operator_bounds(T, K, free, kt) for T in tests]
    f = (red.g.initial - red.g.load)[free]
    with np.load(HERE / f"{label}-hinge.npz", allow_pickle=False) as saved:
        centers = saved["u"]
    np.testing.assert_array_equal(
        centers[:, ~free], data["u"][rows[0]["step"] - 1 : rows[-1]["step"], ~free]
    )
    clock = data["clock"]
    sampled = np.flatnonzero((clock[:, 1] * 64) % 1 == 0) + 1
    assert len(sampled) == 448
    files = {"native": P8 / "native-active.npz", "shifted": P8 / sign / "slip.npz"}
    series = {}
    for name, path in files.items():
        with np.load(path, allow_pickle=False) as saved:
            weights, slip = saved["weight"], saved["slip"]
        count = 200 if name == "native" else 2660
        assert weights.shape == (count,) and slip.shape == (448, count, 3)
        assert (
            np.all(weights > 0)
            and abs(weights.sum() - 1) < 1e-12
            and np.isfinite(slip).all()
        )
        series[name] = weights @ slip
    with np.load(P8 / sign / "principal.npz", allow_pickle=False) as saved:
        np.testing.assert_allclose(
            series["shifted"], saved["signed_area_integral"], rtol=1e-12, atol=1e-17
        )
    results = []
    matched = []
    for row, u in zip(rows, centers, strict=True):
        step = row["step"]
        assert clock[step - 1, 0] == 1 and clock[step - 1, 1] == (step - 512) / 512
        raw, optimized = [
            balance(T, c, K, f, u, kt, row) for T, c in zip(tests, bounds, strict=True)
        ]
        center = np.array(optimized["center_m3"])
        radius = optimized["radius_m3"]
        assert np.linalg.norm(center - raw["center_m3"]) <= radius + raw["radius_m3"]
        item = {
            "step": step,
            "basic": raw,
            "optimized": optimized,
            "magnitude_min_m3": max(0.0, np.linalg.norm(center) - radius),
            "magnitude_max_m3": np.linalg.norm(center) + radius,
        }
        if step in sampled:
            matched.append(step)
            moment = moments[step]
            r = moment["integral_radius_m3"]
            delta = np.linalg.norm(center - moment["integral_m3"])
            assert delta <= radius + r
            (j,) = np.flatnonzero(sampled == step)
            item.update(
                comparison_coordinate=int(j) + 1, moment_difference_m3=float(delta)
            )
            for name, reference in series.items():
                assert reference[j, 2] == 0
                item[name] = {
                    "integral_m3": reference[j, :2].tolist(),
                    **distance(center, radius, reference[j, :2]),
                }
        results.append(item)
    assert matched == list(moments)
    first = next(r["step"] for r in results if r["magnitude_min_m3"] > 0)
    return {
        "case": label,
        "local_sha256": digest(local),
        "moments_sha256": digest(samples),
        "references": {k: digest(v) for k, v in files.items()},
        "basic": bounds[0],
        "optimized": bounds[1],
        "first_positive_lower": first,
        "rows": results,
        "full_history_relative_upper": None,
        "passed": False,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", choices=CASES)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    result = observable(args.case)
    with args.output.open("x", encoding="utf8", newline="\n") as out:
        print(json.dumps(result, indent=2, allow_nan=False), file=out)
    print(args.case, result["first_positive_lower"], result["optimized"])
