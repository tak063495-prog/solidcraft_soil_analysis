"""Locate the net reaction-gap change by stage, shear phase and component."""

import argparse
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from boundary_reaction import dyadic
from closed_loading import HERE, LEVELS, ORIGINAL, read, require, save, sha
from closed_work_gaps import COUNT, GRID, PAIRS, STAGES
from shear_floor_audit import OUT as SOURCE
from shear_floor_audit import reference, validate

OUT = HERE / "shear-floor-reactions.json"
PIN = "74b8cb2b39fbecab5a0df1cb894c9d383343a1258f95234d7bfde1dc473d796c"


def series(root, t):
    items = []
    for n in LEVELS:
        k = str(n)
        path = root / k / "fields" / "reaction.bin"
        info = t["levels"][k]["fields"]["fields"]["reaction"]
        require(
            info["shape"] == [54, 3]
            and info["dtype"] == "<f8"
            and sha(path) == info["sha256"],
            "different reaction history",
        )
        items.append(np.fromfile(path, dtype="<f8").reshape(COUNT, 54, 3))
    return np.stack(items)


def partition(values, trials, slip):
    first, last = min(slip), max(slip)
    require(1 < first < last < GRID, "invalid slip indices")
    spans = {
        "sticking": (0, first - 1),
        "transition": (first - 1, last),
        "sliding": (last, GRID),
    }
    result = {p: {"stages": {}, "shear": {}} for p in PAIRS}
    for j, stage in enumerate(STAGES):
        data, unit = dyadic(values[:, :, j * GRID : (j + 1) * GRID])
        d = unit**2
        for i, key in enumerate(PAIRS):
            gaps = data[:, i] - data[:, i + 1]
            squares = (gaps * gaps).sum(axis=2)
            refs = [
                t["fields"]["reaction"]["by_stage"][stage][key + "_norm"]
                for t in trials
            ]
            for x, y in zip(squares, refs, strict=True):
                require(
                    math.isclose(math.sqrt(int(x.sum()) / d), y, rel_tol=1e-12),
                    "wrong reaction norm",
                )
            a, b = gaps
            delta = ((b - a) * (a + b)).sum(axis=1)
            require(
                np.array_equal(delta, squares[1] - squares[0]),
                "wrong sample difference",
            )
            row = result[key]
            row["stages"][stage] = [d.bit_length() - 1, *map(int, delta.sum(axis=0))]
            if stage == "shear":
                for label, (start, end) in spans.items():
                    row["shear"][label] = [
                        start + 1,
                        end,
                        *map(int, delta[start:end].sum(axis=0)),
                    ]
    for key, row in result.items():
        power = max(r[0] for r in row["stages"].values())
        total = sum(sum(r[1:]) << (power - r[0]) for r in row["stages"].values())
        x, y = (t["fields"]["reaction"]["common"][key + "_norm"] ** 2 for t in trials)
        require(
            abs(total / 2**power - (y - x)) <= 1e-12 * (x + y),
            "wrong overall reaction change",
        )
        require(
            [sum(r[i] for r in row["shear"].values()) for i in range(2, 5)]
            == row["stages"]["shear"][1:],
            "wrong shear partition",
        )
        row["common"] = [power, total]
    return result


def measure(original, prior, root):
    require(sha(SOURCE) == PIN, "different floor archive")
    source = read(SOURCE)
    validate(source)
    base = read(ORIGINAL)
    old, _ = reference()
    refs = {
        "baseline": (base, series(original, base)),
        "lower": (old, series(prior / "lower", old)),
    }
    result = {"archive": PIN, "cases": {}}
    for m, case in source["cases"].items():
        if (root / "stop").exists():
            raise InterruptedError("stopped before next case")
        t = case["trial"]
        values = series(root / m, t)
        tables = {
            name: partition(
                np.stack([fields, values]), (trial, t), case["shear"]["first_slip"]
            )
            for name, (trial, fields) in refs.items()
        }
        for pair, check in case["reaction"].items():
            power, *r = tables["baseline"][pair]["stages"]["recontact"]
            require(
                Fraction(sum(r), 2**power)
                == Fraction(check["total"], 2 ** check["denominator_power"]),
                "wrong recontact contributions",
            )
        result["cases"][m] = tables
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "prior", "root"):
        p.add_argument(name, type=Path)
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    report = measure(a.original, a.prior, a.root)
    if a.check:
        require(report == read(OUT), "different stage reactions")
    else:
        save(OUT, report)
    for m, case in report["cases"].items():
        for name, rows in case.items():
            x = rows["coarse"]
            p, t = x["common"]
            print(m, name, "coarse", t / 2**p)
            print(
                {
                    k: round(100 * sum(v[1:]) / 2 ** v[0] / (t / 2**p), 4)
                    for k, v in x["stages"].items()
                }
            )
            print(
                {
                    k: round(
                        100 * sum(v[2:]) / 2 ** x["stages"]["shear"][0] / (t / 2**p), 4
                    )
                    for k, v in x["shear"].items()
                }
            )
