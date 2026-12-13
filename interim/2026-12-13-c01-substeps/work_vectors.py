"""Distinguish changes seen at common endpoints from work within C-01 load steps."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from work_split import (
    FIELD,
    GRID,
    HERE,
    LEVELS,
    PAIRS,
    POINTS,
    SOURCES,
    WINDOW,
    dyadic,
    fetch,
    read,
    require,
    sha,
)

REFERENCE = HERE / "work-split.json"
KEYS = ("slip_vector", "traction_vector", "within_interval")


def faces(t, p):
    """Split the change of the vector trapezoid, with denominator 4 suppressed."""
    require(
        t.shape == p.shape
        and t.ndim == 5
        and t.shape[:2] == (2, 2)
        and t.shape[2] > 1
        and t.shape[-1] == 3
        and t.dtype == p.dtype == object,
        "invalid endpoint vectors",
    )
    stress = t[:, :, 1:] + t[:, :, :-1]
    slip = np.diff(p, axis=2)
    distance = ((stress[1] + stress[0]) * (slip[1] - slip[0])).sum(axis=-1)
    traction = ((stress[1] - stress[0]) * (slip[1] + slip[0])).sum(axis=-1)
    total = 2 * ((stress[1] * slip[1]) - (stress[0] * slip[0])).sum(axis=-1)
    require(np.array_equal(traction + distance, total), "vector split mismatch")
    return distance, traction


def split(work, unit, t, p, scale):
    # All divisors are powers of two. After harmonization, even the very small
    # changes of the sampled vector products are compared without subtraction loss.
    distance, traction = faces(t, p)
    common = max(unit, scale)
    require(
        unit > 0
        and scale > 0
        and common % unit == common % scale == 0
        and work.shape == t.shape[:-1]
        and work.dtype == object
        and np.array_equal(work[0, :, 0], work[1, :, 0]),
        "incompatible work series",
    )
    w = work * (common // unit)
    gap = w[:, 0, 1:] - w[:, 1, 1:]
    dual = gap.sum(axis=0)[::-1].cumsum(axis=0)[::-1]
    factor = np.stack([dual, -dual])
    first = distance * (common // scale)
    second = traction * (common // scale)
    remainder = np.diff(w[1] - w[0], axis=1) - first - second
    terms = np.stack([x * factor for x in (first, second, remainder)], axis=-1)
    target = gap[1] ** 2 - gap[0] ** 2
    require(
        np.array_equal(terms.sum(axis=(0, 1, 3)), target.sum(axis=0)), "point balance"
    )
    den = common**2

    def real(row):
        return [v / den for v in row]

    return {
        "squared_change": target.sum() / den,
        "terms": real(terms.sum(axis=(0, 1, 2))),
        "points": [real(x) for x in terms.sum(axis=(0, 1))],
        "intervals": [
            {"side": k, "end": j + 1, "terms": real(row)}
            for k, group in enumerate(terms.sum(axis=2))
            for j, row in enumerate(group)
            if any(row)
        ],
    }


def analyze(streams, prior):
    def array(key):
        return np.stack(
            [[h.grid(key, GRID)[WINDOW] for h in group] for group in streams]
        )

    work, unit = dyadic(array(FIELD))
    traction, a = dyadic(array("traction"))
    plastic, b = dyadic(array("plastic_slip"))
    require(
        work.shape == (2, 3, GRID + 1, POINTS)
        and traction.shape == plastic.shape == (*work.shape, 3),
        "wrong common grid",
    )
    first = prior["first_closed"]
    require(
        all(
            np.array_equal(x[0, :, :first], x[1, :, :first])
            for x in (work, traction, plastic)
        ),
        "changed history before closure",
    )
    results = {}
    for i, pair in enumerate(PAIRS):
        region = slice(i, i + 2)
        row = split(
            work[:, region], unit, traction[:, region], plastic[:, region], 4 * a * b
        )
        old = prior["pairs"][pair]
        require(
            row["squared_change"] == old["squared_change"]
            and all(
                math.isclose(math.fsum(x), math.fsum(y), rel_tol=1e-10, abs_tol=1e-30)
                for x, y in zip(row["points"], old["points"], strict=True)
            ),
            "changed work accounting",
        )
        results[pair] = row
    return results


def study(parent, weighted, base75, slip75):
    ref = read(REFERENCE)
    require(
        ref["grid"] == GRID and ref["levels"] == list(LEVELS), "invalid prior report"
    )
    output = {
        "components": list(KEYS),
        "units": "(kPa m)^2",
        "source": sha(REFERENCE),
        "routes": {},
    }
    for route in (*SOURCES, "opening-75"):
        streams = fetch(parent, weighted, base75, slip75, route)
        output["routes"][route] = analyze(streams, ref["routes"][route])
    require(
        output["routes"]["original"] == output["routes"]["alternate"],
        "unequal common paths",
    )
    return output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("parent", "weighted", "base75", "slip75", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    data = study(a.parent, a.weighted, a.base75, a.slip75)
    raw = (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()
    if a.check:
        require(a.output.read_bytes() == raw, "changed vector report")
    else:
        with a.output.open("xb") as stream:
            stream.write(raw)
    for route, record in data["routes"].items():
        for pair, v in record.items():
            print(
                route,
                pair,
                *(round(x * 1e12, 5) for x in [v["squared_change"], *v["terms"]]),
            )
