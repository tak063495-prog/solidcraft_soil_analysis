"""Attribute the change in the recontact reaction norm test to each refinement level."""

import argparse
import math
from pathlib import Path

import numpy as np
from boundary_options import folder, options
from opening import changed, location
from reaction import (
    CONTROL,
    GRID,
    HERE,
    LEVELS,
    TRIAL,
    evaluate,
    partition,
    phases,
    read,
    require,
    series,
    sha,
)
from transfer import folder as initial
from transfer import transfer_case
from uniform import save

CANDIDATE = HERE / "boundary-comparison.json"
OLD = HERE / "reaction.json"


def dyadic(values):
    """All finite binary64 values have a common power-of-two denominator."""
    require(
        values.dtype == np.float64 and np.all(np.isfinite(values)),
        "finite binary64 reactions required",
    )
    ratios = [float(x).as_integer_ratio() for x in values.ravel()]
    unit = max(d for _, d in ratios)
    integers = np.asarray([p * (unit // q) for p, q in ratios], dtype=object)
    return integers.reshape(values.shape), unit


def decompose(rows):
    """Exact identity on stored values, including both changes to the middle level."""
    require(
        rows.dtype == object and rows.shape[:2] == (2, 3),
        "expected two integer triples",
    )
    before, after = rows
    a, b, c = before
    x, y, z = after
    first = (a - b) + (x - y)
    last = (b - c) + (y - z)
    terms = [(x - a) * first, -(y - b) * (first + last), (z - c) * last]

    def total(v):
        return sum(v.ravel())

    start = total((a - b) ** 2 - (b - c) ** 2)
    end = total((x - y) ** 2 - (y - z) ** 2)
    parts = [total(t) for t in terms]
    require(sum(parts) == end - start, "lost cross term")
    return start, end, parts


def compare_levels(before, after, split):
    require(
        before.shape == after.shape == (3, GRID + 1, 54, 3),
        "unexpected reaction layout",
    )
    # The opening endpoint at offset 0 is excluded from the full-stage metric.
    require(np.array_equal(before[:, 0], after[:, 0]), "different opening reactions")
    values, scale = dyadic(np.stack([before, after]))
    pieces = partition(split)
    raw = {
        key: decompose(values[:, :, sl])
        for key, sl in {"all": slice(1, None), **pieces}.items()
    }
    for row in range(2):
        require(sum(raw[k][row] for k in pieces) == raw["all"][row], "phase sum")
    for i in range(3):
        require(sum(raw[k][2][i] for k in pieces) == raw["all"][2][i], "level sum")
    return {
        "denominator_power_of_two": 2 * (scale.bit_length() - 1),
        "integer_numerators": {
            k: {
                "before": str(a),
                "after": str(b),
                "by_level": {str(n): str(v) for n, v in zip(LEVELS, p, strict=True)},
            }
            for k, (a, b, p) in raw.items()
        },
        "margin_millinewton_squared": {
            k: {
                "before": a * 10**12 / (scale * scale),
                "after": b * 10**12 / (scale * scale),
                "by_level": {
                    str(n): v * 10**12 / (scale * scale)
                    for n, v in zip(LEVELS, p, strict=True)
                },
            }
            for k, (a, b, p) in raw.items()
        },
        "first_changed_reaction_sample": {
            str(n): int(index[0]) + 1
            if len(index := np.flatnonzero(np.any(x[1:] != y[1:], axis=(1, 2))))
            else None
            for n, x, y in zip(LEVELS, before, after, strict=True)
        },
    }


def measure(base, work):
    prior = read(OLD)
    require(
        prior["control_sha256"] == sha(CONTROL)
        and prior["candidate_sha256"] == sha(TRIAL),
        "different prior results",
    )
    original, quarter, new = [read(p) for p in (CONTROL, TRIAL, CANDIDATE)]
    require(new["verdict"]["complete"], "incomplete candidate")
    a, _ = series(base, original, initial, transfer_case)
    b, old = series(base, quarter, location, changed)
    c, current = series(
        work, new, lambda w, n: folder(w, n, True), lambda n: options(n, reduced=True)
    )
    split = phases(np.concatenate([a, b, c]))
    require(split == prior["split"], "different split")
    return {
        "prior_sha256": sha(OLD),
        "study_sha256": sha(CANDIDATE),
        **compare_measurements(old, quarter, current, new, split),
    }


def compare_measurements(old, quarter, current, new, split):
    comparison = compare_levels(old, current, split)
    norms = {}
    for label, values, report in (("before", old, quarter), ("after", current, new)):
        source = report["fields"]["reaction"]["by_stage"]["recontact"]
        detail = evaluate(values, split, source)
        totals = comparison["margin_millinewton_squared"]
        for k, value in detail["coarse_minus_fine_kn2"].items():
            require(
                math.isclose(
                    value * 1e12, totals[k][label], rel_tol=1e-9, abs_tol=1e-11
                ),
                "different phase margin",
            )
        norms[label] = source
    return {
        "split": split,
        "metrics": norms,
        **comparison,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    save(args.out, measure(args.base.resolve(), args.work.resolve()))
