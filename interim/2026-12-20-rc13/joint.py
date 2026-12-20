"""Tighten the block enclosure by sharing a direction with feedback error.

At each stage x already bounds the unknown contact forces. Treat E x as
extra input disks *before* applying P, instead of summing lengths after P.
Two iterations of inclusion refine these bounds without assuming that a
smaller box is invariant. Keep the original enclosure as another upper bound.
"""

import argparse
import json
import sys
from fractions import Fraction
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc11"))
from history import c, integrate, np, records, require, verified

# isort: split
from dual import (
    SCALE,
    B,
    ceil_root,
    compare,
    majorant,
    norms,
    orient,
    suggest,
    unit_response,
    up,
)


def support(matrix, weights, radii, square):
    """Cauchy bounds with directional weights. A weight need only be positive.

    For unit n, t_i = |M_i^T n|, h = sum r_i t_i + sqrt(square sum t_i^2).
    Then h^2 <= (sum r_i a_i + b) sum (r_i/a_i + square/b) t_i^2.
    Choose a second set of weights biased toward the dominant direction
    of the first Gram matrix. Only the integer upper bounds are used.
    """
    result = majorant(matrix, weights, radii, square)
    prec = SCALE**3
    for j, (row, w) in enumerate(
        zip(matrix.reshape(len(radii), 2, -1), weights, strict=True)
    ):
        if not result[j]:
            continue
        a = np.maximum(w, 1)
        for k in range(2):
            b = ceil_root(square * (a @ a))
            v = up(prec * radii, a)
            if b:
                v += up(prec * square.numerator, b * square.denominator)
            gram = (row * np.repeat(v, 2)) @ row.T
            x, y, z = gram[0, 0], gram[0, 1], gram[1, 1]
            rad = ceil_root((x - z) ** 2 + 4 * y * y)
            lam = (x + z + rad + 1) // 2
            result[j] = min(result[j], ceil_root(Fraction(lam * (a @ radii + b), prec)))
            if k or not rad:
                break
            # Mix the dominant axis with 1/8 isotropic weight to avoid
            # singular weights. Accuracy of this choice is immaterial.
            s, t = row
            scale = 16 * rad
            scores = (
                (
                    (8 * rad + 7 * (x - z)) * s * s
                    + 28 * y * s * t
                    + (8 * rad - 7 * (x - z)) * t * t
                )
                .reshape(-1, 2)
                .sum(axis=1)
            )
            a = np.array([max(1, isqrt(v // scale)) for v in scores], object)
    return result


def gain(parts, prior, center, square):
    C, E, D, F = [np.asarray(v, object) for v in parts]
    C, D = orient(C), orient(D)
    require(min(F.flat) >= 0)
    eye = np.eye(len(C), dtype=int).astype(object) * SCALE
    r = prior + center
    out = []
    for sign in (1, -1):
        A = eye - sign * C
        P = suggest(A)
        op, left = compare(sign * C, E, P)
        rhs = up(majorant(P, left, r, square), SCALE)
        x = unit_response(op, rhs)
        require(
            x is not None and min(x) >= 0 and np.all(SCALE * x >= op @ x + SCALE * rhs)
        )
        defect = SCALE * eye - P @ A
        residual = norms(defect)
        for _ in range(2):
            expanded = r + up(E @ x, SCALE)
            limit = up(
                SCALE * support(P, left, expanded, square) + residual @ x, SCALE**2
            )
            x = np.minimum(x, limit)
        output = D @ P
        direct = norms(output)
        rem = norms(D @ defect) + F * SCALE**2
        separate = SCALE * majorant(output, direct, r, square) + (direct @ E) @ x
        joint = SCALE * support(output, direct, r + up(E @ x, SCALE), square)
        cap = up(B * (np.minimum(separate, joint) + rem @ x), SCALE**3)
        out.append(np.minimum(cap, up(B * ((norms(D) + F) @ x), SCALE)))
    return np.maximum(*out)


def check(work, side):
    before = verified(c.load(records(883)[0]), 883)[side]["feedback"]
    after = integrate(work, 883, side, refined=gain)
    require(
        before["operators"] == after["operators"]
        and np.all(np.asarray(after["incoming"]) <= np.asarray(before["incoming"]))
    )
    print(side, before["history_upper"], after["history_upper"], flush=True)
    return {
        "before": before["history_upper"],
        "after": after["history_upper"],
        "incoming": after["incoming"],
        "operators": after["operators"],
        "side": side,
        "steps": [
            [u["step"], sum(u["transferred"]), sum(v["transferred"])]
            for u, v in zip(before["terms"], after["terms"], strict=True)
        ],
    }


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("work", type=Path)
    arg.add_argument("side", choices=("plus", "minus"))
    arg.add_argument("--save", action="store_true")
    a = arg.parse_args()
    report = check(a.work, a.side)
    path = HERE / f"joint-{a.side}.json"
    if a.save:
        with path.open("x", newline="\n") as fp:
            json.dump(report, fp, indent=2)
            fp.write("\n")
    else:
        require(report == c.load(path))
