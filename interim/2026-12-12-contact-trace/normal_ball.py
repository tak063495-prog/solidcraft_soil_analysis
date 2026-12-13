"""Localize the normal secant matrix over a ball about a saved C-02 state."""

import argparse
import csv
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from normal_distance import (
    BALL_NM,
    HASHES,
    KN,
    digest,
    geometry,
    maps,
    paths,
    read_loads,
    residual,
    write,
)
from normal_load import MASS, ROOT
from normal_opening import ROUND_M, operators
from normal_paths import HERE

DEPTH = 6
RADII_NM = (20.0, 200.0)
# Bernstein inner products on the reference triangle, with area normalized to one.
BERN = MASS @ np.linalg.inv(ROOT)


@lru_cache(maxsize=1)
def matrices(depth):
    if type(depth) is not int or not 0 <= depth <= 7:
        raise ValueError("unexpected patch depth")
    children = operators()[1].reshape(4, 15, 15)
    q = ROOT[None]
    levels = []
    for i in range(depth + 1):
        areas = 0.5 / 4**i
        grams = areas * (q.transpose(0, 2, 1) @ BERN @ q)
        grams = (grams + grams.transpose(0, 2, 1)) / 2
        np.testing.assert_allclose(
            grams.sum(axis=0), 0.5 * ROOT.T @ MASS, rtol=0, atol=2e-14
        )
        sensitivity = np.sqrt(2.0) * np.linalg.norm(q, axis=2) * (1 + 1e-10)
        levels.append((q, sensitivity, grams))
        if i < depth:
            q = (children @ q[:, None]).reshape(-1, 15, 15)
    return levels


def enclosure(gap, indices, limit_nm, depth):
    """C <= H <= C+U for every displacement within the requested free-DOF ball."""
    if (
        gap.shape != (25,)
        or not np.isfinite(gap).all()
        or not np.isfinite(limit_nm)
        or limit_nm < 0
    ):
        raise ValueError("invalid ball")
    layers = matrices(depth)
    full, unclear = np.zeros((2, 25, 25))
    units = 0
    for face in indices:
        field = gap[face]
        local = np.ix_(face, face)
        parents = np.array([0])
        for d, (q, sensitivity, grams) in enumerate(layers):
            coeff = q[parents] @ field
            shift = sensitivity[parents] * (1e-9 * limit_nm) + ROUND_M
            closed = np.all(coeff < -shift, axis=1)
            opened = np.all(coeff > shift, axis=1)
            if closed.any():
                full[local] += grams[parents[closed]].sum(axis=0)
            parents = parents[~(closed | opened)]
            if not len(parents):
                break
            if d == depth:
                unclear[local] += grams[parents].sum(axis=0)
                units += len(parents)
                break
            parents = (parents[:, None] * 4 + np.arange(4)).ravel()
    return full, unclear, units / (2 * 4**depth)


def directions(k, jump, lift):
    """A compact subspace to choose virtual displacements with no shear work."""
    a = k.T @ lift
    d = jump @ lift
    rhs = np.column_stack([d.T, a.T @ jump.T])
    raw = np.linalg.solve(a.T @ a, rhs)
    q, _ = np.linalg.qr(raw)
    basis = lift @ q
    return basis, k.T @ basis, jump @ basis


def local_test(basis, kb, jump, db, r, allowed, eps, full, unclear, kn):
    mid = full + unclear / 2
    # Supplied kb is the product of bulk stiffness transpose by the basis.
    # The caller provides B^T as well to assemble the center on free coordinates.
    a = kb + kn * jump.T @ mid @ db
    lam = max(0.0, float(np.linalg.eigvalsh(unclear)[-1])) * (1 + 1e-10)
    extra = kn**2 * lam / 2 * (db.T @ unclear @ db)
    rhs = basis.T @ r
    vec = np.linalg.solve(a.T @ a + extra, rhs)
    v = basis @ vec
    b = db @ vec
    value = abs(float(v @ r))
    deduction = allowed * np.linalg.norm(v) + eps * np.linalg.norm(b)
    second = kn * np.sqrt(lam / 2 * max(0.0, float(b @ unclear @ b)))
    denom = (np.linalg.norm(a @ vec) + second) * (1 + 1e-10)
    bound = max(0.0, value - deduction) / denom if denom else 0.0
    if not np.isfinite(bound):
        raise ValueError("nonfinite local evaluation")
    return bound * 1e9, v


def check_path(setup, direction, indices, gap, r, allowed, radius, steps, wide, depth):
    _, k, jump, _, _ = setup
    basis, kb, db = direction
    rows = []
    combined = wide.copy()
    for i in steps:
        terms = []
        for limit in RADII_NM:
            full, unclear, area = enclosure(gap[i], indices, limit, depth)
            low, v = local_test(
                basis, kb, jump, db, r[i], allowed[i], radius[i], full, unclear, KN
            )
            # Independently reconstruct the denominator and numerator from v.
            b = jump @ v
            center = k.T @ v + KN * jump.T @ (full + unclear / 2) @ b
            lam = max(0.0, np.linalg.eigvalsh(unclear)[-1]) * (1 + 1e-10)
            den = np.linalg.norm(center) + KN * np.sqrt(
                lam / 2 * max(0.0, b @ unclear @ b)
            )
            num = (
                abs(r[i] @ v)
                - radius[i] * np.linalg.norm(b)
                - allowed[i] * np.linalg.norm(v)
            )
            direct = 1e9 * max(0.0, num) / (den * (1 + 1e-10)) if den else 0.0
            if not np.isclose(direct, low, atol=1e-10, rtol=1e-10):
                raise ValueError("inconsistent test direction")
            # Outside this ball we can use only the radius itself.
            usable = min(limit, direct, low)
            combined[i] = max(combined[i], usable)
            terms.append([float(usable), float(area)])
        rows.append([int(i) + 1, float(wide[i]), *terms, float(combined[i])])
    return combined, rows


def compare(g, side, folders, root, prior, depth):
    with (HERE / "normal-load.csv").open(encoding="utf8") as f:
        steps = [
            int(row["step"]) - 1 for row in csv.DictReader(f) if row["side"] == side
        ]
    if len(steps) != 182 or steps != sorted(set(steps)):
        raise ValueError("partial set changed")
    histories = {}
    for points, sha, clock, u, ids, other, ix in paths(g, side, folders):
        if not histories:
            setup = maps(g, ids, other)
            free, k, jump, lift, _ = setup
            direction = directions(k, jump, lift)
        path = root / f"{side}-{points}.npz"
        old = prior[str(points)]
        if old["kinematics_sha256"] != sha or old["pressure_sha256"] != digest(path):
            raise ValueError("different operator record")
        force, radius = read_loads(path, sha)
        r, allowed = residual(g, free, u, clock, force, jump)
        gap = u[:, free] @ jump.T
        wide = np.array(old["lower_nm"])
        combined, rows = check_path(
            setup, direction, ix, gap, r, allowed, radius, steps, wide, depth
        )
        outside = np.flatnonzero(combined > BALL_NM)
        peak = int(np.argmax(combined))
        summary = {
            "outside": len(outside),
            "first": int(outside[0]) + 1 if len(outside) else None,
            "maximum_nm": float(combined[peak]),
            "peak_step": peak + 1,
            "additional": int(np.sum((wide <= BALL_NM) & (combined > BALL_NM))),
        }
        print(side, points, summary, flush=True)
        histories[str(points)] = {"summary": summary, "rows": rows}
    return histories


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("first", "second", "pressure", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--depth", type=int, default=DEPTH)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    geom = geometry()
    path = HERE / "normal-distance.json"
    prior = json.loads(path.read_bytes())
    data = {
        "distance_sha256": digest(path),
        "depth": args.depth,
        "radii_nm": RADII_NM,
        "columns": [
            "step",
            "global_nm",
            "[bound_nm,uncertain_m2] at 20 nm",
            "[bound_nm,uncertain_m2] at 200 nm",
            "combined_nm",
        ],
        "sides": {
            side: compare(
                geom,
                side,
                (args.first, args.second),
                args.pressure,
                prior["sides"][side],
                args.depth,
            )
            for side in HASHES
        },
    }
    write(data, args.output, args.check)
