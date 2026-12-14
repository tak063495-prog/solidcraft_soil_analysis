"""Locate contributions to the C-01 cumulative dissipation dot product by contact point."""

import argparse
from pathlib import Path

import numpy as np
from boundary_reaction import dyadic
from dissipation_origin import GRID, POINTS, STAGES
from matched_audit import HERE, read, require, save, sha
from recontact_carry import ORIGINAL, TRIAL, decompose_history, load_values
from recontact_carry import OUT as CARRY

OUT = HERE / "recontact-points.json"
TERMS = ("carried", "mixed", "added")


def by_point(through, values, expected):
    """Expand the two refinements at each point, keeping both mixed products."""
    require(
        through.shape == (3, 1, POINTS)
        and through.dtype == values.dtype == object
        and values.shape == (3, GRID, POINTS),
        "wrong history dimensions",
    )
    a, b = np.diff(through, axis=0)
    x, y = np.diff(values - through, axis=0)
    products = [GRID * (a * b)[0], (a * y + x * b).sum(0), (x * y).sum(0)]
    subtotal = sum(products)
    coarse, fine = np.diff(values, axis=0)
    exact = coarse * fine
    require(
        np.array_equal(subtotal, exact.sum(0))
        and sum(subtotal) == int(expected["dot_numerator"]),
        "different total",
    )
    rows = {}
    for term, vector in zip(TERMS, products, strict=True):
        require(sum(vector) == int(expected["terms"][term]), "different " + term)
        rows[term] = list(map(str, vector))
    rows["total"] = list(map(str, subtotal))
    rows["negative_samples"] = (exact < 0).sum(0).tolist()
    return rows


def locate(folder, report, carry):
    values = load_values(folder, report)
    require(decompose_history(values, report) == carry, "different source products")
    scaled, unit = dyadic(values)
    power = 2 * (unit.bit_length() - 1)
    require(power == carry["denominator_power_of_two"], "different units")
    first = STAGES.index("recontact") + 1
    end = scaled[:, first * GRID - 1 : first * GRID]
    stages = {}
    for i, name in enumerate(STAGES[first:], first):
        block = scaled[:, i * GRID : (i + 1) * GRID]
        stages[name] = by_point(end, block, carry["stages"][name])
    return {"denominator_power_of_two": power, "stages": stages}


def previous(original, doubled):
    carry = read(CARRY)
    require(
        sha(ORIGINAL) == carry["baseline_sha256"]
        and sha(TRIAL) == carry["trial_sha256"],
        "wrong study",
    )
    return {
        "carry_sha256": sha(CARRY),
        "baseline": locate(original, read(ORIGINAL), carry["baseline"]),
        "doubled": locate(doubled, read(TRIAL)["recontact_75"], carry["trial"]),
    }


def check_terms(points, carry):
    """Verify the compressed arrays and their signed totals without solver files."""
    require(
        points["denominator_power_of_two"] == carry["denominator_power_of_two"],
        "different units",
    )
    require(tuple(points["stages"]) == tuple(STAGES[-3:]), "wrong stages")
    inherited = None
    for stage, row in points["stages"].items():
        source = carry["stages"][stage]
        require(
            set(row) == {*TERMS, "total", "negative_samples"}
            and all(len(v) == POINTS for v in row.values()),
            "wrong point count",
        )
        require(inherited is None or inherited == row["carried"], "changed carry")
        inherited = row["carried"]
        sums = [0] * POINTS
        for key in TERMS:
            vector = list(map(int, row[key]))
            require(sum(vector) == int(source["terms"][key]), "different product")
            sums = [a + b for a, b in zip(sums, vector, strict=True)]
        require(
            sums == list(map(int, row["total"]))
            and sum(sums) == int(source["dot_numerator"]),
            "different total",
        )
        for n, v in zip(row["negative_samples"], sums, strict=True):
            require(
                type(n) is int
                and 0 <= n <= GRID
                and (n > 0 or v >= 0)
                and (n < GRID or v < 0),
                "wrong sign count",
            )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("original", type=Path)
    cli.add_argument("doubled", type=Path)
    cli.add_argument("--output", type=Path, default=OUT)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report = previous(args.original, args.doubled)
    old = read(CARRY)
    check_terms(report["baseline"], old["baseline"])
    check_terms(report["doubled"], old["trial"])
    if args.check:
        require(read(args.output) == report, "different contributions")
    else:
        save(args.output, report)
