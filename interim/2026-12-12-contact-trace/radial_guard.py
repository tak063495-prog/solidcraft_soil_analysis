"""Project the existing force-space rounding ball onto one signed radial direction."""

import argparse
import hashlib
import json
import math
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from local_history import CASES, HERE, reference, verdict, verify
from trace_bound import load


def require(value, message):
    if not value:
        raise ValueError(message)


def dyadic(values):
    """Use a common positive power-of-two denominator for binary64 entries."""
    pairs = [float(x).as_integer_ratio() for x in values]
    denominator = max(d for _, d in pairs)
    return [n * (denominator // d) for n, d in pairs], denominator


def ceil_sqrt(square):
    """Upper dyadic endpoint with absolute grid spacing 2^-80."""
    require(square >= 0, "negative squared norm")
    n, d = square.numerator << 160, square.denominator
    q = math.isqrt(n // d)
    if q * q * d < n:
        q += 1
    return F(q, 1 << 80)


def projected_squared(columns, direction):
    # The denominator for v cancels exactly between ||A.T v||² and ||v||².
    numerators, _ = dyadic(direction)
    scale = sum(x * x for x in numerators)
    require(scale > 0 and columns, "zero direction or empty operator")
    square = F(0)
    for col, denominator in columns:
        dot = sum(x * y for x, y in zip(col, numerators, strict=True))
        square += F(dot * dot, denominator * denominator)
    return square / scale


def tighter(row, columns, v, inverse_norm):
    require(
        np.isfinite(v).all()
        and math.isclose(
            np.linalg.norm(v), row["signed_center_m"], rel_tol=1e-13, abs_tol=0
        ),
        "different signed center",
    )
    projected = ceil_sqrt(projected_squared(columns, v))
    # Keep the existing force allowance for all earlier history bounds.
    # Change only the support subtracted in the final lower estimate.
    force = F(row["force_guard_kn"])
    previous = F(row["force_displacement_m"])
    eps = F(row["remainder_m"])
    require(
        0 < previous <= eps
        and math.isclose(float(previous), float(force) * inverse_norm, rel_tol=1e-14),
        "wrong force allowance",
    )
    directed = min(previous, force * (projected + F(inverse_norm) / 10**9))
    other = eps - previous
    center = F(row["signed_center_m"]) * (1 - F(2, 10**10))
    along = F(row["support"]) * F(row["history"])
    lower = max(F(0), center - along - other - directed) * 10**9
    floor = math.nextafter(float(lower), 0.0)
    require(F(floor) <= lower and floor <= row["upper_nm"], "inconsistent bounds")
    return {
        "step": row["step"],
        "old_lower_nm": row["lower_nm"],
        "upper_nm": row["upper_nm"],
        "old_force_nm": float(previous * 10**9),
        "other_remainder_nm": float(other * 10**9),
        "projected_inverse_upper": math.nextafter(float(projected), math.inf),
        "directed_force_nm": math.nextafter(float(directed * 10**9), math.inf),
        "lower_nm": max(row["lower_nm"], floor),
    }


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def compute(label):
    require(__debug__ and label in CASES, "normal Python and a known case required")
    base, source = reference(label)
    history = HERE / f"{label}-local.json"
    cache = HERE / f"{label}-hinge.npz"
    trace = json.loads(history.read_bytes())
    rows = verify(trace)
    require(trace["case"] == label and trace["passed"] is False, "wrong history")
    ctx = load(source["sign"], source["stop"])
    A = ctx.A
    inverse_norm = base["inverse_frobenius"]
    require(
        A.shape == (600, 600)
        and math.isclose(np.linalg.norm(A), inverse_norm, rel_tol=1e-13),
        "different inverse",
    )
    columns = [dyadic(col) for col in A.T]
    results = []
    with np.load(cache, allow_pickle=False) as archived:
        u, actions = archived["u"], archived["actions"]
        require(
            u.shape == ctx.u.shape and actions.shape == (len(rows), 600), "wrong cache"
        )
        for i, row in enumerate(rows):
            if row["step"] < trace["first_failure"]:
                continue
            require(row["step"] == ctx.start + i, "wrong row")
            v = (u[i] - ctx.u[i])[ctx.red.free] - actions[i]
            bound = tighter(row, columns, v, inverse_norm)
            results.append(bound | {"before": verdict(row), "after": verdict(bound)})
    return {
        "case": label,
        "first_failure": trace["first_failure"],
        "consecutive": trace["consecutive"],
        "passed": False,
        "full_history_relative_upper": None,
        "reference_sha256": digest(history),
        "cache_sha256": digest(cache),
        "rows": results,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = {label: compute(label) for label in CASES}
    if args.check:
        require(data == json.loads(args.output.read_bytes()), "record mismatch")
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as stream:
            print(json.dumps(data, indent=2, allow_nan=False), file=stream)
    for label, case in data.items():
        print(label, [r for r in case["rows"] if r["before"] != r["after"]])
