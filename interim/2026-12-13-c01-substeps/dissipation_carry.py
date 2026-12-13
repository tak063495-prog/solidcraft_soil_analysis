"""Separate cumulative work differences at opening, reclosure and subsequent loading."""

import argparse
from pathlib import Path

import numpy as np
from boundary_options import folder
from boundary_reaction import CANDIDATE, dyadic
from current_audit import replay
from dissipation_origin import GRID, NAME, POINTS, STAGES, grid, metric
from recontact_analysis import FLOOR
from recontact_floor import checked_trial, destination
from uniform import LEVELS, read, require, save, sha


def factor(parts):
    """Exact coarse-by-fine products. Include all cross terms of the cumulative sum."""
    require(
        len(parts) == 3 and all(v.dtype == object and v.shape[0] == 3 for v in parts),
        "expected integer triples",
    )
    deltas = [np.diff(v, axis=0) for v in np.broadcast_arrays(*parts)]
    matrix = [[sum((x[0] * y[1]).ravel()) for y in deltas] for x in deltas]
    a, b = np.diff(sum(parts), axis=0)
    dot = sum((a * b).ravel())
    require(sum(map(sum, matrix)) == dot, "inexact decomposition")
    return {
        "dot_numerator": str(dot),
        "matrix_numerators": [[str(v) for v in r] for r in matrix],
    }


def classify(signs):
    negative = np.flatnonzero(signs < 0)
    return {
        "negative_samples": len(negative),
        "first_negative": int(negative[0]) + 1 if len(negative) else None,
        "last_negative": int(negative[-1]) + 1 if len(negative) else None,
    }


def decompose(data, source):
    require(
        data.shape == (3, len(STAGES) * GRID, POINTS)
        and np.all(data >= 0)
        and np.all(np.diff(data, axis=1) >= 0)
        and STAGES[2] == "open"
        and STAGES[3] == "recontact",
        "invalid cumulative work",
    )
    exact, scale = dyadic(data)
    opening = exact[:, 3 * GRID - 1 : 3 * GRID]
    end = exact[:, 4 * GRID - 1 : 4 * GRID]
    steps = exact[:, 3 * GRID : 4 * GRID]
    x, y = np.diff(steps, axis=0)
    signs = (x * y).sum(axis=1)
    entry = data[:, 4 * GRID - 1 : 4 * GRID]
    detail = {}
    for index in range(3, len(STAGES)):
        stage = STAGES[index]
        sl = slice(index * GRID, (index + 1) * GRID)
        values = data[:, sl]
        cumulative = metric(NAME, *values)
        require(
            source["by_stage"][stage] == {"points": GRID, **cumulative},
            "different cumulative work score",
        )
        exact_stage = exact[:, sl]
        if index == 3:
            close = exact_stage - opening
            later = np.zeros_like(opening)
        else:
            close = end - opening
            later = exact_stage - end
        product = factor([opening, close, later])
        require(
            cumulative["cosine"] is None
            or np.sign(cumulative["cosine"]) == np.sign(int(product["dot_numerator"])),
            "inconsistent cosine",
        )
        detail[stage] = {
            "cumulative": cumulative,
            "since_end_of_recontact": metric(NAME, *(values - entry))
            if index > 3
            else None,
            **product,
        }
    return {
        "denominator_power_of_two": 2 * (scale.bit_length() - 1),
        "matrix_order": ["through_opening", "during_recontact", "since_recontact"],
        "recontact_pointwise_dot": classify(signs),
        "recontact_endpoint": metric(NAME, *entry),
        "stages": detail,
    }


def measure(work, report, where):
    source = read(report)
    series = []
    for n in LEVELS:
        path = where(work, n)
        level = source["levels"][str(n)]
        samples = grid(path / "dissipation.jsonl", level)
        fields = replay(path, level).grid(NAME, GRID)
        require(np.array_equal(samples, fields), "different work histories")
        series.append(samples)
    data = np.stack(series)
    return {"source_sha256": sha(report), **decompose(data, source["fields"][NAME])}


def comparison(work):
    checked_trial(work, FLOOR)
    return {
        "before": measure(work, CANDIDATE, lambda w, n: folder(w, n, True)),
        "after": measure(work, FLOOR, destination),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    save(args.output, comparison(args.work.resolve()))
