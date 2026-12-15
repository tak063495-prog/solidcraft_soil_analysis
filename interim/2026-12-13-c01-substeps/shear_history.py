"""Audit widening adjacent-level gaps during shear with exact stored binary64 values."""

import argparse
import json
import math
from itertools import groupby
from pathlib import Path

import numpy as np
from boundary_reaction import dyadic
from closed_loading import (
    BASE_SHA,
    HERE,
    LEVELS,
    MODES,
    parent,
    read,
    require,
    save,
    sha,
)
from closed_loading_audit import inspect_level
from closed_work_gaps import GRID, POINTS, profile
from opening_gate import evaluate
from sliding_cap import PREVIOUS, PREVIOUS_SHA, references

KEYS = ("reaction", "elastic_energy", "plastic_dissipation")
OUT = HERE / "shear-history.json"


def accepted(folder, row, n):
    path = folder / "dissipation.jsonl"
    require(sha(path) == row["receipt"]["dissipation.jsonl"], "wrong accepted history")
    bins = [[] for _ in range(GRID)]
    prev = 0
    with path.open("rb") as stream:
        for raw in stream:
            stage, t, _ = json.loads(raw)
            if stage != 1:
                continue
            require(prev < t <= 1, "wrong shear order")
            bins[math.ceil(t * GRID) - 1].append(t)
            prev = t
    require(
        sum(map(len, bins)) == row["stages"][1]["accepted"] and prev == 1,
        "different accepted count",
    )
    return [
        profile(times, i, n, 1)["widths_times_N"] for i, times in enumerate(bins, 1)
    ]


def compress(widths):
    result = []
    end = 0
    for group, items in groupby(widths):
        end += sum(1 for _ in items)
        result.append([end, group])
    require(end == GRID, "incomplete widths")
    return result


def switches(states):
    require(
        states.shape == (3, GRID + 1, POINTS)
        and np.all(states == states[0])
        and np.isin(states, [1, 2]).all(),
        "different contact regimes",
    )
    slip = (states[0] == 2).astype(int)
    require(
        not slip[0].any() and slip[-1].all() and np.all(np.diff(slip, axis=0) >= 0),
        "expected one stick-to-slip transition per point",
    )
    # One-based common sample at which each (zero-based) point is first sliding.
    return np.argmax(slip, axis=0).tolist()


def decomposition(values, ref, regions):
    require(
        values.shape[:2] == (3, GRID + 1) and values.ndim == 3,
        "expected three complete series",
    )
    ints, unit = dyadic(values)
    a, b, c = ints
    coarse = a - b
    fine = b - c
    sums = [(v * v).sum(axis=1) for v in (coarse, fine)]
    for key, square in zip(("coarse", "fine"), sums, strict=True):
        norm = math.sqrt(sum(square[1:]) / (unit * unit))
        require(
            math.isclose(norm, ref[key + "_norm"], rel_tol=1e-12),
            "changed reference gap",
        )
    delta = sums[1] - sums[0]

    # Also compute the change of squared gaps independently as a dot product
    # of summed adjacent gaps with their change on each common interval.
    def gradient(x):
        return ((x[1:] + x[:-1]) * (x[1:] - x[:-1])).sum(axis=1)

    steps = gradient(fine) - gradient(coarse)
    require(np.array_equal(steps, np.diff(delta)), "wrong gap increments")
    data = {}
    weight = unit * unit
    total = sum(delta[1:])
    for name, (start, end) in regions.items():
        require(0 <= start < end <= GRID, "invalid observation window")
        window = delta[start + 1 : end + 1]
        inherited = (end - start) * delta[start]
        change = sum(steps[k] * (end - k) for k in range(start, end))

        # At each observation point, split the difference into the old
        # squared gap, the interaction with new values, and the new part.
        def parts(x, start=start, end=end):
            inc = x[start + 1 : end + 1] - x[start]
            return 2 * (inc * x[start]).sum(), (inc * inc).sum()

        p, q = parts(fine)
        r, s = parts(coarse)
        interaction = p - r
        local = q - s
        require(
            inherited + change == sum(window) and interaction + local == change,
            "nonclosing shear attribution",
        )
        data[name] = {
            "first": start + 1,
            "last": end,
            "carried": inherited / weight,
            "interaction": interaction / weight,
            "increments": local / weight,
            "observed": sum(window) / weight,
            "positive_samples": int(sum(v > 0 for v in window)),
        }
    cumulative = np.cumsum(delta[1:])
    first = None
    if total:
        first = next(
            (i + 2 for i in reversed(range(GRID)) if cumulative[i] * total <= 0), 1
        )
    require(cumulative[-1] == total, "wrong final sign")
    return {
        "denominator_power": weight.bit_length() - 1,
        "numerator": int(total),
        "total": total / weight,
        "last_sign_from": first,
        "windows": data,
        "peak_increase": int(np.argmax(delta[1:])) + 1,
        "peak_decrease": int(np.argmin(delta[1:])) + 1,
    }


def analyze(histories, trial, folders):
    require(
        len(histories) == 3 and trial["verdict"]["complete"], "need a completed trial"
    )

    def grid(key):
        return np.stack(
            [
                h.grid(key, GRID)[GRID - 1 : 2 * GRID].reshape(GRID + 1, -1)
                for h in histories
            ]
        )

    onsets = switches(grid("contact_status"))
    first, last = min(onsets), max(onsets)
    groups = {
        "sticking": (0, first - 1),
        "transition": (first - 1, last),
        "sliding": (last, GRID),
        "last_quarter": (3 * GRID // 4, GRID),
    }
    widths = {}
    for folder, n in zip(folders, LEVELS, strict=True):
        intervals = accepted(folder, trial["levels"][str(n)], n)
        widths[str(n)] = {
            "runs": compress(intervals),
            "counts": {
                name: sum(map(len, intervals[a:b])) for name, (a, b) in groups.items()
            },
        }
    return {
        "first_slip": onsets,
        "widths_times_N": widths,
        "metrics": {
            k: decomposition(grid(k), trial["fields"][k]["by_stage"]["shear"], groups)
            for k in KEYS
        },
    }


def audit(original, root):
    base, _ = references()
    prior = read(PREVIOUS)
    build = parent()["build"]
    report = {"sources": [BASE_SHA, PREVIOUS_SHA], "cases": {}}
    for mode in ("baseline", *MODES):
        trial = base if mode == "baseline" else prior["cases"][mode]["trial"]
        folders = [
            (original if mode == "baseline" else root / mode) / str(n) for n in LEVELS
        ]
        histories = []
        for n, folder in zip(LEVELS, folders, strict=True):
            row, h = inspect_level(folder, n, mode, build)
            ref = trial["levels"][str(n)]
            require(all(ref[k] == v for k, v in row.items()), "different level")
            histories.append(h)
        require(evaluate(trial["levels"], histories) == trial, "different scores")
        result = analyze(histories, trial, folders)
        report["cases"][mode] = result
        require(
            result["first_slip"] == report["cases"]["baseline"]["first_slip"],
            "different transition samples",
        )
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("original", type=Path)
    cli.add_argument("root", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = audit(args.original, args.root)
    if args.check:
        require(data == read(OUT), "different shear report")
    else:
        save(OUT, data)
    for key, case in data["cases"].items():
        print(
            key,
            [
                (name, v["total"], v["last_sign_from"])
                for name, v in case["metrics"].items()
            ],
        )
