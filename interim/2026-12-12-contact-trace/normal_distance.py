"""Necessary displacement to restore normal equilibrium, independent of shear history."""

import argparse
from pathlib import Path

import numpy as np
from normal_paths import DEPTH, HASHES, KN, digest, geometry, paths
from opening_history import NAMES
from traction_history import peak, write

TOL = 1e-10
BALL_NM = 10.0
PENALTIES = (0.0, 0.25, 1.0, 4.0)


def maps(g, ids, other):
    free = np.isnan(g.constraint)
    nodes = np.full(len(free), -1, dtype=int)
    nodes[free] = np.arange(free.sum())
    pos, neg = nodes.reshape(-1, 3)[ids], nodes.reshape(-1, 3)[other]
    if (
        min(pos.min(), neg.min()) < 0
        or free.sum() != 600
        or np.unique(np.r_[pos, neg]).size != 150
    ):
        raise ValueError("expected two disjoint free faces")
    eye = np.eye(free.sum())
    jump = eye[pos[:, 2]] - eye[neg[:, 2]]
    # The horizontal test values on corresponding nodes are exactly equal.
    lift = eye.copy()
    lift[pos[:, :2]] = lift[neg[:, :2]]
    lift = np.delete(lift, pos[:, :2].ravel(), axis=1)
    np.testing.assert_array_equal(lift[pos[:, :2]], lift[neg[:, :2]])
    shape = g.scalar_c[:, ids]
    mass = (shape.T * g.area) @ shape
    return free, g.k[np.ix_(free, free)], jump, lift, mass


def tests(k, jump, lift, mass, kn, penalties=PENALTIES):
    """Generate test directions. No inverse estimate is needed for the bound."""
    np.testing.assert_array_equal(jump @ jump.T, 2 * np.eye(len(jump)))
    np.testing.assert_allclose(mass, mass.T, rtol=0, atol=1e-14)
    if kn <= 0 or np.linalg.eigvalsh(mass)[0] <= 0:
        raise ValueError("expected positive stiffness and Gram matrix")
    lam = np.linalg.eigvalsh(mass)[-1] * (1 + 1e-12)
    d = jump @ lift
    center = k.T @ lift + kn / 2 * jump.T @ mass @ d
    gram = center.T @ center
    penalty = kn**2 * lam / 2 * d.T @ mass @ d
    for f in penalties:
        yield lift @ np.linalg.solve(gram + f * penalty, d.T), lam


def norm(x):
    return np.linalg.norm(x, axis=1)


def distance_terms(v, r, force_radius, allowed, k, jump, mass, kn, lam):
    """Directly evaluate the test, even when a computed test is suboptimal."""
    if (
        np.min(force_radius) < 0
        or np.min(allowed) < 0
        or not np.isfinite(v).all()
        or not np.isfinite(r).all()
        or v.shape != r.shape
    ):
        raise ValueError("invalid residual or radius")
    b = v @ jump.T
    mb = b @ mass
    center = v @ k + (kn / 2) * (mb @ jump)
    # H is the averaged closed-area Gram matrix. 0 <= H <= M gives
    # ||B^T (H-M/2)b|| <= sqrt(lambda_max(M) * b^T M b / 2).
    uncertain = kn * np.sqrt(lam / 2 * np.maximum(0.0, np.sum(b * mb, axis=1)))
    denominator = (norm(center) + uncertain) * (1 + 1e-10)
    work = abs(np.sum(r * v, axis=1))
    slack = allowed * norm(v) + force_radius * norm(b)
    low = np.divide(
        np.maximum(0.0, work - slack),
        denominator,
        out=np.zeros_like(work),
        where=denominator > 0,
    )
    if not np.isfinite(low).all():
        raise ValueError("nonfinite distance")
    return low, np.stack([work, slack, denominator], axis=1)


def residual(g, free, u, clock, force, jump):
    factor = np.where(clock[:, 0] == 0, clock[:, 1], 1.0)
    load = (1 - factor[:, None]) * g.initial + factor[:, None] * g.load
    scale = np.maximum(1.0, norm(load))
    matrix = g.k[free]
    applied = load[:, free] - g.initial[free]
    internal = u @ matrix.T
    seam = force @ jump
    r = internal - applied + seam
    # Absolute dot-product scale for a further numerical guard. This does
    # not turn floating point calculations into directed interval arithmetic.
    guard = 1e-12 * (norm(abs(u) @ abs(matrix).T) + norm(applied) + norm(seam) + scale)
    return r, TOL * scale + guard


def solve(g, setup, probes, clock, u, force, radius):
    free, k, jump, _, mass = setup
    r, allowed = residual(g, free, u, clock, force, jump)
    seed = (r @ jump.T) / 2
    best = np.zeros(len(u))
    details = np.zeros((len(u), 4))
    for i, (probe, lam) in enumerate(probes):
        v = seed @ probe.T
        low, terms = distance_terms(v, r, radius, allowed, k, jump, mass, KN, lam)
        keep = low > best
        details[keep, 0] = i
        details[keep, 1:] = terms[keep]
        best = np.maximum(best, low)
    return best * 1e9, details


def summary(low, mask):
    ix = np.flatnonzero(mask)
    over = ix[low[ix] > BALL_NM]
    return {
        "count": len(ix),
        "outside": len(over),
        "first_outside": int(over[0]) + 1 if len(over) else None,
        "peak_nm": peak(low, ix),
    }


def read_loads(file, sha):
    with np.load(file, allow_pickle=False) as data:
        force, radius = data["normal"], data["radius"]
        if (
            data["source"].item() != sha
            or data["depth"].item() != DEPTH
            or force.shape != (4156, 25)
            or radius.shape != (4156,)
            or np.min(radius) < 0
            or not np.isfinite(force).all()
            or not np.isfinite(radius).all()
        ):
            raise ValueError("wrong pressure history")
    return force, radius


def analyze(g, side, folders, root):
    histories = {}
    for points, sha, clock, u, ids, other, _ in paths(g, side, folders):
        if not histories:
            setup = maps(g, ids, other)
            probes = list(tests(*setup[1:], KN))
        path = root / f"{side}-{points}.npz"
        force, radius = read_loads(path, sha)
        low, details = solve(g, setup, probes, clock, u, force, radius)
        index = int(np.argmax(low))
        j, work, err, denom = details[index]
        all_rows = summary(low, np.ones(len(low), dtype=bool))
        stages = {s: summary(low, clock[:, 0] == i) for i, s in enumerate(NAMES)}
        if sum(d["outside"] for d in stages.values()) != all_rows["outside"]:
            raise ValueError("different stage counts")
        histories[str(points)] = {
            "kinematics_sha256": sha,
            "pressure_sha256": digest(path),
            "all": all_rows,
            "stages": stages,
            "peak_test": {
                "penalty": PENALTIES[int(j)],
                "work": float(work),
                "deduction": float(err),
                "denominator": float(denom),
            },
            "lower_nm": [float(x) for x in low],
        }
        print(side, points, all_rows, flush=True)
    return histories


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("first", "second", "pressure", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    geom = geometry()
    report = {
        "relative_force_tolerance": TOL,
        "radius_nm": BALL_NM,
        "full_history_relative_upper": None,
        "pressure_depth": DEPTH,
        "penalties": PENALTIES,
        "sides": {
            s: analyze(geom, s, (args.first, args.second), args.pressure)
            for s in HASHES
        },
    }
    write(report, args.output, args.check)
