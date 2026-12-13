"""Recenter the finest C-02 paths for the normal-only equilibrium subproblem."""

import argparse
import json
from pathlib import Path

import numpy as np
from normal_ball import HERE, maps, paths, read_loads, residual
from normal_distance import HASHES, KN, TOL, digest, geometry, norm, write
from normal_load import ROOT, SHAPE_NORM, assemble, integrate_load
from normal_paths import DEPTH, SECOND
from traction_rule import grid_rule

TARGET_NM = 2.0
MAX_UPDATES = 6


def exact(gap, ix, depth=DEPTH):
    local, mass = integrate_load(-(gap[ix] @ ROOT.T), depth)
    return -KN * assemble(local, ix), KN * SHAPE_NORM * mass


def upper_nm(k, b, delta, load_difference, radius, guard, lower):
    if radius < 0 or guard < 0 or lower <= 0:
        raise ValueError("invalid uncertainty")
    # The tangential forces of the original discrete solution are unchanged.
    defect = k @ delta + b.T @ load_difference
    return (np.linalg.norm(defect) + np.sqrt(2) * radius + guard) * 1e9 / lower


def update(gap, diff, compliance, shape, w):
    # The quadrature derivative is a predictor only. The next residual always
    # uses the clipped quartic pressure integral and its uncertainty estimate.
    inside = shape @ gap < 0
    gram = shape.T @ ((w * inside)[:, None] * shape)
    return np.linalg.solve(np.eye(len(gap)) + KN * gram @ compliance, diff)


def correct(k, b, ix, gaps, offset, initial, errors, guard, stop):
    lower = float(np.linalg.eigvalsh((k + k.T) / 2)[0]) * (1 - 1e-10)
    if lower <= 0:
        raise ValueError("noncoercive stiffness")
    v = np.linalg.solve(k, b.T)
    comp = b @ v
    shape, w = grid_rule(3, ix)
    coefficients = np.zeros_like(gaps)
    corrections = np.zeros((len(gaps), len(k)))
    bounds = np.zeros((len(gaps), 2))
    steps = np.zeros(len(gaps), dtype=int)
    for i, gap in enumerate(gaps):
        if i % 16 == 0 and stop and stop.exists():
            raise InterruptedError("stopped before next contact state")
        force, radius = initial[i], errors[i]
        z = coefficients[i]
        delta = corrections[i]
        for j in range(MAX_UPDATES + 1):
            diff = force - offset[i]
            high = upper_nm(k, b, delta, diff, radius, guard[i], lower)
            if not np.isfinite(high):
                raise ValueError("nonfinite bound")
            if not j:
                bounds[i, 0] = high
            bounds[i, 1] = high
            steps[i] = j
            if high <= TARGET_NM or j == MAX_UPDATES:
                break
            z += update(gap + b @ delta, diff - z, comp, shape, w)
            delta[:] = -v @ z
            force, radius = exact(gap + b @ delta, ix)
    np.testing.assert_allclose(corrections, -coefficients @ v.T, rtol=0, atol=1e-16)
    return lower, coefficients, corrections, bounds, steps


def run(g, side, folders, pressure, out, check):
    folder = SECOND / side
    audit = json.loads((folder / "audit.json").read_bytes())
    n, sha, clock, u, ids, other, ix = list(paths(g, side, folders))[-1]
    if (
        n != 42560
        or audit["sign"] != side
        or audit["files"]["kinematics.npz"] != sha
        or not 0 <= audit["max_replayed_force"] < TOL
    ):
        raise ValueError("missing original equilibrium")
    base = HERE / "normal-distance.json"
    prior = json.loads(base.read_bytes())["sides"][side][str(n)]
    file = pressure / f"{side}-{n}.npz"
    if prior["pressure_sha256"] != digest(file):
        raise ValueError("changed continuous pressure")
    initial, errors = read_loads(file, sha)
    free, k, b, _, _ = maps(g, ids, other)
    gaps = u[:, free] @ b.T
    r, guard = residual(g, free, u, clock, np.zeros_like(initial), b)
    offset = -r @ b.T / 2
    lam, z, corrections, bounds, steps = correct(
        k, b, ix, gaps, offset, initial, errors, guard, out / "stop"
    )
    displacement = norm(corrections) * 1e9
    ball = HERE / "normal-ball.json"
    result = json.loads(ball.read_bytes())
    if result["distance_sha256"] != digest(base):
        raise ValueError("incorrect lower bound source")
    low = np.asarray(prior["lower_nm"])
    for i, _, _, _, distance in result["sides"][side][str(n)]["rows"]:
        low[i - 1] = distance
    if np.any(low > displacement + bounds[:, 1]):
        raise ValueError("incompatible distance bounds")
    cache = out / (side + ".npz")
    fields = {
        "coefficients": z,
        "bounds_nm": bounds,
        "steps": steps,
        "displacement_nm": displacement,
    }
    if check:
        with np.load(cache, allow_pickle=False) as data:
            for key, value in fields.items():
                np.testing.assert_array_equal(data[key], value)
    else:
        with cache.open("xb") as stream:
            np.savez(stream, **fields)
    counts = np.bincount(steps, minlength=MAX_UPDATES + 1)
    report = {
        "source_sha256": sha,
        "audit_sha256": digest(folder / "audit.json"),
        "pressure_sha256": digest(file),
        "ball_sha256": digest(ball),
        "corrections_sha256": digest(cache),
        "min_stiffness_kn_m": lam,
        "update_counts": counts.tolist(),
        "max_initial_upper_nm": float(bounds[:, 0].max()),
        "max_corrected_upper_nm": float(bounds[:, 1].max()),
        "max_correction_nm": float(displacement.max()),
        "peak_correction_step": int(displacement.argmax()) + 1,
        "unresolved_steps": (np.flatnonzero(bounds[:, 1] > TARGET_NM) + 1).tolist(),
        "outside_10nm_even_with_error": int(np.sum(displacement - bounds[:, 1] > 10.0)),
    }
    print(
        side,
        counts,
        report["max_corrected_upper_nm"],
        report["max_correction_nm"],
        flush=True,
    )
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("first", "second", "pressure", "cache", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    if not args.check:
        args.cache.mkdir(parents=True, exist_ok=False)
    geom = geometry()
    data = {
        "trial_radius_nm": TARGET_NM,
        "max_updates": MAX_UPDATES,
        "frozen_original_tangential_forces": True,
        "friction_rebalanced": False,
        "full_history_relative_upper": None,
        "sides": {
            side: run(
                geom,
                side,
                (args.first, args.second),
                args.pressure,
                args.cache,
                args.check,
            )
            for side in HASHES
        },
    }
    write(data, args.output, args.check)
