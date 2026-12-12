"""Replay P23's sliding intervals and separate traction rotation from elastic coupling."""

import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.with_name("2026-11-29-remaining-p23") / "c01/alternate"
sys.path.insert(0, str(HERE.with_name("2026-11-28-remaining-p16")))
from attribution import operators

KN, KT, MU = 1e6, 2e5, 0.3


def length(x):
    return np.linalg.norm(x, axis=-1)


def mean_pair(x):
    return (x[0] + x[1]) / 2


def change(x):
    return x[1] - x[0]


def action(matrix, v):
    return np.einsum("...ij,...j->...i", matrix, v)


def replay(start, end, tau, parts):
    """Map one affine half increment to its secant in the fully sliding regime."""
    if parts <= 0 or np.any(start[:, 2] >= 0) or np.any(end[:, 2] >= 0):
        raise ValueError("requires a closed interval")
    radius = -MU * KN * start[:, 2]
    np.testing.assert_allclose(length(tau), radius, atol=1e-12, rtol=0)
    unit = tau / radius[:, None]
    delta = (end - start) / parts
    axes = []
    ratios = []
    projectors = []
    margin = np.inf
    for part in range(1, parts + 1):
        trial = tau + KT * delta[:, :2]
        mag = length(trial)
        new = -MU * KN * (start[:, 2] + part * delta[:, 2])
        if not np.all(mag > new):
            raise ValueError("non-sliding point")
        margin = min(margin, (mag - new).min())
        nxt = trial / mag[:, None]
        axis = (unit + nxt) / 2
        if length(axis).min() < 1e-8:
            raise ValueError("degenerate secant")
        axes.append(axis)
        ratios.append((radius + new) / (radius + mag))
        projectors.append(
            np.eye(2)
            - axis[:, :, None] * axis[:, None, :] / length(axis)[:, None, None] ** 2
        )
        tau = new[:, None] * nxt
        radius, unit = new, nxt
    return tau, np.array(axes), np.array(ratios), np.array(projectors), float(margin)


def split(jump, q, t, parts=8):
    widths = np.diff(t)
    if not np.all(widths > 0):
        raise ValueError("progress")
    v = np.diff(jump, axis=0) / widths[:, None, None]
    rates = np.diff(q, axis=0) / widths[:, None, None]
    np.testing.assert_allclose(KN * jump[:, :, 2], q[:, :, 2], rtol=0, atol=1e-12)
    rows = [replay(jump[i], jump[i + 1], q[i, :, :2], parts) for i in range(2)]
    tau, m, r, p, margin = map(np.asarray, zip(*rows, strict=True))
    worst = abs(tau - q[1:, :, :2]).max()
    np.testing.assert_allclose(tau, q[1:, :, :2], atol=1e-12, rtol=0)
    d = np.zeros((*v.shape, 3))
    d[:, :, 2, 2] = KN
    d[:, :, :2, 2] = -MU * KN * m.mean(axis=1)
    d[:, :, :2, :2] = KT * (r[..., None, None] * p).mean(axis=1)
    np.testing.assert_allclose(action(d, v), rates, rtol=0, atol=3e-9)
    # First split the actual traction-rate change at each source.
    normal = np.zeros_like(v[0])
    normal[:, 2] = KN * change(v)[:, 2]
    capacity = np.zeros_like(normal)
    capacity[:, :2] = change(d[:, :, :2, 2] * v[:, :, 2, None])
    rotation = np.zeros_like(normal)
    rotation[:, :2] = change(action(d[:, :, :2, :2], v[:, :, :2]))
    direct = {"normal": normal, "capacity": capacity, "rotation": rotation}
    np.testing.assert_allclose(sum(direct.values()), change(rates), rtol=0, atol=5e-9)
    # Then separate the dependence on the unknown change in jump rate.
    common = mean_pair(v)

    def tangential(x):
        return np.column_stack([x, np.zeros(len(x))])

    sources = {
        "capacity_axis": tangential(change(d[:, :, :2, 2]) * common[:, 2, None]),
        "direction_projector": tangential(
            KT
            * action(
                (mean_pair(r)[..., None, None] * change(p)).mean(axis=0), common[:, :2]
            )
        ),
        "radius_ratio": tangential(
            KT
            * action(
                (change(r)[..., None, None] * mean_pair(p)).mean(axis=0), common[:, :2]
            )
        ),
    }
    np.testing.assert_allclose(
        sum(sources.values()), action(change(d), common), rtol=0, atol=1e-11
    )
    return (
        direct,
        sources,
        mean_pair(d),
        change(v),
        change(rates),
        float(worst),
        float(margin.min()),
    )


def analyze(op, A, states, record):
    t = np.array(record["halves"])
    values = [states[x] for x in t]
    q = np.array([v["traction"] for v in values])
    u = np.array([v["u"] for v in values]).reshape(3, -1)
    j = np.einsum("qij,tj->tqi", op.system.c, u)
    direct, sources, average, dv, dq, error, margin = split(j, q, t)
    target = record["point"]
    direction = dv[target, :2] / length(dv[target, :2])
    np.testing.assert_allclose(
        dv[target, :2], record["velocity_change_m"][:2], atol=5e-14, rtol=0
    )
    # Matrix rows are destination components, columns source components.
    B = A[3 * target : 3 * target + 2].reshape(2, 32, 3)

    def contributions(b, x):
        return np.einsum("iqj,qj->qi", b, x)

    full = contributions(B, dq)
    np.testing.assert_allclose(
        full, np.array(record["traction_point_vectors_m"])[:, :2], atol=5e-16, rtol=0
    )
    isolated = {k: contributions(B, x) for k, x in direct.items()}
    np.testing.assert_allclose(sum(isolated.values()), full, atol=1e-14, rtol=0)
    equilibrium = dv.ravel() - A @ dq.ravel()
    jac = np.eye(96) - np.einsum("iqj,qjk->iqk", A.reshape(96, 32, 3), average).reshape(
        96, 96
    )
    sensitivity = np.linalg.solve(jac, A)
    coupled = {
        k: contributions(sensitivity[3 * target : 3 * target + 2].reshape(2, 32, 3), x)
        for k, x in sources.items()
    }
    propagated = np.linalg.solve(jac, equilibrium).reshape(32, 3)
    closure = sum(coupled.values()).sum(axis=0) + propagated[target, :2]
    np.testing.assert_allclose(closure, dv[target, :2], rtol=0, atol=1e-13)

    def score(components):
        projected = {k: x @ direction for k, x in components.items()}
        total = sum(projected.values())
        return {
            "projection_m": {k: x.tolist() for k, x in projected.items()},
            "sum_m": {k: float(x.sum()) for k, x in projected.items()},
            "net_m": total.tolist(),
            "largest_positive_point": int(total.argmax()),
            "largest_negative_point": int(total.argmin()),
        }

    return {
        "route": record["route"],
        "point": target,
        "progress": t.tolist(),
        "traction_error_kpa": error,
        "min_sliding_margin_kpa": margin,
        "condition_2": float(np.linalg.cond(jac)),
        "velocity_change_norm_m": float(length(dv[target, :2])),
        "direct": score(isolated),
        "coupled": score(coupled),
        "direct_equilibrium_residual_m": float(
            equilibrium.reshape(32, 3)[target, :2] @ direction
        ),
        "coupled_equilibrium_residual_m": float(propagated[target, :2] @ direction),
        "coupled_reconstruction_error_m": float(length(closure - dv[target, :2])),
    }


def measure():
    op, L = operators()
    np.testing.assert_array_equal(op.system.normal, np.tile([0.0, 0.0, 1.0], (32, 1)))
    for key, value in [("kt", KT), ("kn", KN), ("mu", MU)]:
        np.testing.assert_array_equal(getattr(op.system, key), np.full(32, value))
    A = L["jump"].reshape(96, 96).T
    source = BASE / "velocity.json"
    raw = source.read_bytes().replace(b"\r\n", b"\n")
    hashes = {source.name: hashlib.sha256(raw).hexdigest()}
    cases = []
    for route in ["outer", "middle"]:
        path = BASE / f"{route}-equilibria.json.gz"
        hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        with gzip.open(path, "rt") as f:
            states = {row["progress"]: row for row in json.load(f)}
        assert len(states) == 5
        for record in json.loads(raw):
            if record["route"] == route:
                cases.append(analyze(op, A, states, record))
    assert [x["point"] for x in cases] == [21, 25] * 2
    return {"source_sha256": hashes, "parts": 8, "cases": cases}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    result = measure()
    with args.output.open("x", newline="\n") as f:
        print(json.dumps(result, indent=2, allow_nan=False), file=f)
