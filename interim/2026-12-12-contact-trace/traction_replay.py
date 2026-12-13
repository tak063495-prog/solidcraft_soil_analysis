"""Reassemble C-02 nodal forces and signed slip on fixed P8 displacements."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from normal_load_history import (
    HASHES,
    HERE,
    P8,
    chain,
    digest,
    geometry,
    layout,
    replay,
)
from traction_rule import active_rule, grid_rule

sys.path.insert(0, str(HERE.with_name("2026-12-12-contact-refinement")))
from audit import WIDTH, material

SLIP = {
    "plus": "d96f9bf7c04bc71182033428ca39b0bb634bd700b97fdc0d99474cd9a69b5fa9",
    "minus": "571861f2dc378e823d44f7acce786a783a927ca73075b7941f92d2ab230ee410",
}
PARTS = {"plus": 12364637, "minus": 12364717}
RULES = ("active", "matched", "q6", "d2", "d3", "d4")


def sources(g, side):
    folder = P8 / side
    hashes, clock, _, normal, _, _ = replay(side, g)
    hashes["slip.npz"] = digest(folder / "slip.npz")
    if hashes["slip.npz"] != SLIP[side] or not np.all(clock[:, 2] == WIDTH):
        raise ValueError("active records or partition width changed")
    blocks, law = chain.face.base.prev.geometry(folder)
    if law != {
        "normal_stiffness_kpa_m": 1e6,
        "tangential_stiffness_kpa_m": 2e5,
        "friction_coefficient": 0.3,
    }:
        raise ValueError("unsupported contact law")
    ids, indices, xy, shapes = layout(g, blocks)
    other = np.full(25, -1)
    for (pair, *_), ix in zip(blocks, indices, strict=True):
        other[ix] = pair[0]
    for (pair, *_), ix in zip(blocks, indices, strict=True):
        np.testing.assert_array_equal(other[ix], pair[0])
    if len(set(other)) != 25 or (other < 0).any() or np.intersect1d(ids, other).size:
        raise ValueError("missing opposite face")
    np.testing.assert_allclose(g.nodes[other], g.nodes[ids], atol=1e-14, rtol=0)
    with np.load(folder / "kinematics.npz", allow_pickle=False) as kin:
        u = kin["u"].reshape(len(clock), -1, 3)
    jumps = u[:, ids] - u[:, other]
    np.testing.assert_allclose(jumps[:, :, 2] @ shapes.T, normal, atol=1e-15, rtol=0)
    return clock, jumps, u, ids, other, indices, xy, hashes


def balance_inputs(g, clock, u, ids, other):
    """Retain just the 150 contact coordinates and the other free residual norm."""
    free = np.isnan(g.constraint).reshape(-1, 3)
    if free.sum() != 600 or not free[ids].all() or not free[other].all():
        raise ValueError("expected two free faces")
    outside = free.copy()
    outside[ids] = outside[other] = False
    before = np.empty((len(u), 2, len(ids), 3))
    fixed = np.empty(len(u))
    scale = np.empty(len(u))
    for i, ((phase, t, _), field) in enumerate(zip(clock, u, strict=True)):
        load = (1 - t) * g.initial + t * g.load if phase == 0 else g.load
        base = (g.k @ field.ravel() + g.initial - load).reshape(-1, 3)
        before[i] = base[ids], base[other]
        fixed[i] = np.linalg.norm(base[outside])
        scale[i] = max(np.linalg.norm(load), 1.0)
    return before, fixed, scale


def balance(load, before, fixed, scale):
    """Both faces receive equal and opposite contact forces, in kN."""
    a = before[:, 0] + load
    b = before[:, 1] - load
    return np.sqrt(fixed**2 + np.sum(a * a + b * b, axis=(1, 2))) / scale


def integrate(jumps, shape, rules, anchors, *, reference=None, stop=None):
    if (
        jumps.shape != (len(anchors), 25, 3)
        or shape.shape[1] != 25
        or not np.isfinite(jumps).all()
        or not np.isfinite(shape).all()
    ):
        raise ValueError("unexpected jumps")
    m = len(shape)
    weights = np.stack(list(rules.values()))
    if (
        weights.shape != (len(rules), m)
        or np.any(weights <= 0)
        or not np.allclose(weights.sum(axis=1), 1, rtol=0, atol=2e-14)
    ):
        raise ValueError("invalid weights")
    weighted = np.ascontiguousarray((weights[:, None, :] * shape.T).reshape(-1, m))
    force = np.empty((len(anchors), len(rules), 25, 3))
    signed = np.empty((len(anchors), len(rules), 2))
    previous = np.zeros((m, 3))
    tau = np.zeros((m, 2))
    slip = np.zeros_like(tau)
    counts = np.zeros((len(anchors), 4), dtype=np.int64)
    difference = 0.0
    obs = 0
    for i, nodal in enumerate(jumps):
        if i % 64 == 0 and stop and stop.exists():
            raise InterruptedError("stop requested between increments")
        target = shape @ nodal
        n = np.maximum(
            1, np.ceil(np.linalg.norm(target - previous, axis=1) / WIDTH)
        ).astype(int)
        q, ds, st = material(previous, target, tau, n)
        tau = q[:, :2]
        previous = target
        slip += ds
        counts[i, :3] = np.bincount(st, minlength=3)
        counts[i, 3] = n.sum()
        force[i] = (weighted @ q).reshape(-1, 25, 3)
        signed[i] = weights @ slip
        if anchors[i] and reference is not None:
            history, status = reference
            np.testing.assert_array_equal(st, status[obs])
            difference = max(difference, float(abs(slip - history[obs, :, :2]).max()))
            obs += 1
    if reference is not None and (
        obs != len(reference[0]) or difference >= 1e-13 or reference[0][:, :, 2].any()
    ):
        raise ValueError("saved slip not reproduced")
    if not np.isfinite(force).all() or not np.isfinite(signed).all():
        raise ValueError("nonfinite result")
    return {
        k: (force[:, i], signed[:, i], counts) for i, k in enumerate(rules)
    }, difference


def evaluate(g, side, root):
    root.mkdir(parents=True, exist_ok=False)
    folder = P8 / side
    clock, jumps, u, ids, other, indices, xy, hashes = sources(g, side)
    anchors = (clock[:, 1] * 64) % 1 == 0
    before, fixed, scale = balance_inputs(g, clock, u, ids, other)
    np.savez(
        root / "bulk.npz",
        clock=clock,
        before=before,
        fixed=fixed,
        scale=scale,
        ids=ids,
        xy=xy,
    )
    with np.load(folder / "principal.npz", allow_pickle=False) as data:
        principal = {k: data[k] for k in data.files}
    metadata = {"side": side, "hashes": hashes, "rules": {}}
    stop = root.parent / "stop"
    with np.load(folder / "slip.npz", allow_pickle=False) as data:
        shape, matched = active_rule(
            data["position"][:, :2], data["parent"], data["weight"], indices
        )
        np.testing.assert_allclose(
            shape @ xy, data["position"][:, :2], rtol=0, atol=2e-14
        )
        ratio = matched / data["weight"]
        metadata["weight_ratio"] = [float(ratio.min()), float(ratio.max())]
        results, err = integrate(
            jumps,
            shape,
            {"active": data["weight"], "matched": matched},
            anchors,
            reference=(data["slip"], data["status"]),
            stop=stop,
        )
        metadata["active_slip_max_m"] = err
        load, signed, counts = results["active"]
        if counts[:, 3].sum() != PARTS[side]:
            raise ValueError("different active substeps")
        np.testing.assert_allclose(
            signed[anchors],
            principal["signed_area_integral"][:, :2],
            atol=1e-13,
            rtol=0,
        )
        check = balance(load, before, fixed, scale)
        metadata["active_balance_max"] = float(check.max())
        if not check.max() < 1e-10:
            raise ValueError(f"original equilibrium changed: {check.max()}")
    for name in RULES:
        if name not in results:
            depth = 0 if name == "q6" else int(name[1])
            shape, w = grid_rule(depth, indices)
            ref = None
            if depth == 0:
                np.testing.assert_allclose(
                    shape, g.scalar_c[:, ids], rtol=0, atol=2e-15
                )
                ref = (principal["slip"], principal["status"])
            part, err = integrate(
                jumps, shape, {name: w}, anchors, reference=ref, stop=stop
            )
            if ref is not None:
                metadata["passive_slip_max_m"] = err
            results.update(part)
        force, signed, counts = results.pop(name)
        target = root / f"{name}.npz"
        np.savez(target, force=force, signed=signed, counts=counts)
        meta = {
            "points": int(counts[0, :3].sum()),
            "partitions": int(counts[:, 3].sum()),
            "sha256": digest(target),
        }
        metadata["rules"][name] = meta
        print(
            side,
            name,
            meta["points"],
            float(balance(force, before, fixed, scale).max()),
            flush=True,
        )
    metadata["bulk_sha256"] = digest(root / "bulk.npz")
    with (root / "summary.json").open("x", encoding="utf8") as out:
        json.dump(metadata, out, indent=2, allow_nan=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--side", choices=HASHES)
    args = parser.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    geom = geometry()
    for sign in [args.side] if args.side else HASHES:
        evaluate(geom, sign, args.root / sign)
