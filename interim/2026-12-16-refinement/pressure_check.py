"""Bound normal force integration error at the verified dense-grid displacements."""

import hashlib
import json
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import numpy as np
from contact import CT, require, source

# isort: split
from normal_rational import dyadic, error_atto, normal
from pressure_partial import ATTO, dual, moments, polynomial


def bound(ratio, change, radius, load):
    # Only normal forces are enclosed here. The bulk and tangential
    # contributions still use the measured binary64 residual.
    v, d = dyadic(load)
    lower = max(1, math.isqrt(v @ v) // d)
    require(0 <= ratio < 1.0e-10 and change >= 0 and radius >= 0, "invalid residual")
    return math.ceil(
        (Fraction(float(ratio)) + Fraction(change + radius, lower * ATTO)) * ATTO
    )


def forces(
    u,
    ids,
    other,
    ix,
    exe,
    recorded,
    residual,
    load,
    *,
    first=1,
    details=None,
    target_atto=10**8,
):
    require(0 < target_atto <= 10**8, "invalid normal refinement target")
    require(1 <= first <= 4156 and len(u) == 4157 - first, "invalid path extent")
    counts = {"open": 0, "compression": 0, "partial": 0}
    partial = []
    summary = []
    for j, row in enumerate(u.reshape(-1, 250, 3)):
        a, b = row[ids, 2], row[other, 2]
        kind, _, value = normal(a, b, ix)
        counts[kind] += 1
        if kind == "partial":
            partial.append((j, polynomial(a, b, ix)))
        else:
            err = error_atto(value, -recorded[j])
            summary.append((j, 0, err, bound(residual[j], err, 0, load[j]), 0))
    for start in range(0, len(partial), 12):
        block = partial[start : start + 12]
        requests = [(c, 10) for _, p in block for c in p]
        answers = moments(exe, requests)
        for i, (j, coeff) in enumerate(block):
            pair = answers[2 * i : 2 * i + 2]
            for depth in range(10, 14):
                if depth > 10:
                    pair = moments(exe, [(c, depth) for c in coeff])
                exact, radius = dual(pair, ix)
                change = error_atto(exact, -recorded[j])
                upper = bound(residual[j], change, radius, load[j])
                if upper < target_atto:
                    break
            summary.append((j, radius, change, upper, depth))
    require(sorted(j for j, *_ in summary) == list(range(len(u))), "missing checks")
    if details is not None:
        details.extend(sorted(summary))
    worst = max(summary, key=lambda r: r[3])
    return {
        "classes": counts,
        "max_radius_atto_kn": max(r[1] for r in summary),
        "max_change_atto_kn": max(r[2] for r in summary),
        "max_depth": max(r[4] for r in summary),
        "max_ratio_atto": worst[3],
        "increment": worst[0] + first,
        "below": sum(r[3] < 10**8 for r in summary),
    }


def check(base, root, side, exe):
    g, clock, ids, other, ix, key, _ = source(base, side)
    fac = np.where(clock[:, 0] == 0, clock[:, 1], 1.0)
    load = (1 - fac[:, None]) * g.initial + fac[:, None] * g.load
    result = {}
    for label in ("seven", "eight"):
        name = label + side
        path = root / (name + ".npz")
        with np.load(root / (name + ".verified.npz"), allow_pickle=False) as a:
            stats = a["stats"]
            sha = hashlib.sha256(path.read_bytes()).hexdigest()
            require(
                sha == str(a["sha256"]) and stats.shape == (4156, 3),
                "unverified history",
            )
        with np.load(path, allow_pickle=False) as a:
            require(
                key == str(a["source"]) and str(a["side"]) == side, "unexpected source"
            )
            u = a["u"]
            q = a["contact"]
            residual = a["checks"][:, 0]
        # Reassemble the measured ratio for the recorded normal force.
        # This removes any discrepancy with the kernel replay's rounded jump.
        free = np.isnan(g.constraint)
        for j, row in enumerate(u):
            r = (g.k @ row + g.initial - load[j]).reshape(-1, 3)
            r[ids] += q[j]
            r[other] -= q[j]
            actual = np.linalg.norm(r.ravel()[free]) / max(1.0, np.linalg.norm(load[j]))
            require(abs(actual - residual[j]) <= 2.0e-14, "different saved residual")
            residual[j] = max(actual, residual[j])
        result[label] = {
            "sha256": sha,
            **forces(u, ids, other, ix, exe, q[:, :, 2], residual, load),
        }
        print(side, label, result[label], flush=True)
    src = CT / "normal_partial.rs"
    result["source"] = hashlib.sha256(src.read_bytes()).hexdigest()
    (root / (side + ".normal.json")).write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "normal.exe"
        subprocess.run(
            [
                "rustc",
                "--edition=2021",
                "-O",
                "-C",
                "overflow-checks=yes",
                CT / "normal_partial.rs",
                "-o",
                exe,
            ],
            check=True,
        )
        check(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], exe)
