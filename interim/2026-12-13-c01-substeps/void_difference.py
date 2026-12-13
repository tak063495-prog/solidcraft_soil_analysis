"""Resolve the geostatic void-ratio trend without subtracting rounded ratios near 0.7."""

import argparse
import math
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np
from assess import GRID, metric
from current_audit import replay
from fixed_transfer import LEVELS, MID, NINETY, baseline, location, validated
from mid_reclosure import folder
from uniform import read, require, save, sha
from volume_audit import seed


def pairwise(left, right, initial):
    require(
        left.shape == right.shape
        and left.ndim == 3
        and left.shape[-1] == 6
        and np.isfinite(left).all()
        and np.isfinite(right).all(),
        "invalid engineering strain",
    )
    # Sum all six signed terms together before multiplying by the volume ratio.
    a = left[:, :, :3].reshape(-1, 3)
    b = right[:, :, :3].reshape(-1, 3)
    change = np.fromiter(
        (
            math.fsum((x, y, z, -i, -j, -k))
            for (x, y, z), (i, j, k) in zip(a, b, strict=True)
        ),
        dtype=float,
        count=len(a),
    )
    return ((1 + initial) * np.exp(b.sum(axis=1)) * np.expm1(change)).reshape(
        left.shape[:-1]
    )


def reference(strain, initial):
    with localcontext() as ctx:
        ctx.prec = 60
        scale = Decimal.from_float(initial) + 1
        # Independent high precision reconstruction from the original binary64
        # strain components. Round once only for the stored-value comparison.
        for x, y, z in strain[:, :, :3].reshape(-1, 3):
            trace = sum(Decimal.from_float(float(t)) for t in (x, y, z))
            yield scale * trace.exp() - 1


def decimal_check(strains, stored, deltas, initial):
    with localcontext() as ctx:
        ctx.prec = 60
        results = []
        previous = None
        for i, s in enumerate(strains):
            series = list(reference(s, initial))
            rounded = np.asarray(series, dtype=float)
            actual = stored[i].ravel()
            require(np.all((actual >= 0.5) & (actual < 1.0)), "different spacing")
            steps = abs(rounded - actual) / np.spacing(0.7)
            bounds = {
                "changed": int(np.count_nonzero(steps)),
                "max_ulps": int(steps.max()),
            }
            require(steps.max() <= 1, "larger than one ulp")
            if previous is not None:
                exact = np.fromiter(
                    (float(a - b) for a, b in zip(previous, series, strict=True)),
                    dtype=float,
                )
                diff = np.abs(deltas[i - 1].ravel() - exact)
                require(
                    np.all(diff <= 2e-15 * np.abs(exact) + 1e-55),
                    "difference did not match high precision",
                )
                bounds["max_pair_error"] = float(diff.max())
            previous = series
            results.append(bounds)
        return results


def study(work):
    earlier = baseline(work)
    later = validated(work)
    strains = []
    stored = []
    for n in LEVELS:
        a = replay(folder(work, n), earlier["levels"][str(n)])
        b = replay(location(work, n), later["levels"][str(n)])
        for name, values in (("strain", strains), ("void", stored)):
            v = a.grid(name, GRID)[:GRID]
            require(
                np.array_equal(v, b.grid(name, GRID)[:GRID]), "different initial state"
            )
            values.append(v)
    check = metric("void", *stored)
    for report in (earlier, later):
        require(
            {"points": GRID, **check}
            == report["fields"]["void"]["by_stage"]["geostatic"],
            "changed stored trend",
        )
    initial = seed()
    d = [pairwise(strains[i], strains[i + 1], initial) for i in (0, 1)]
    # Recenter on the middle level without a second subtraction.
    alternate = metric("void", d[0], np.zeros_like(d[0]), -d[1])
    return {
        "source_sha256": [sha(MID), sha(NINETY)],
        "initial_ratio": initial,
        "coordinates": GRID,
        "components_per_level": stored[0].size,
        "stored": check,
        "unrounded_differences": alternate,
        "decimal60": decimal_check(strains, stored, d, initial),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = study(args.work.resolve())
    if args.check:
        require(read(args.output) == result, "different geostatic study")
    else:
        save(args.output, result)
