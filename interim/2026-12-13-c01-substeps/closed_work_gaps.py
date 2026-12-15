"""Attribute squared work-gap changes to accepted recontact intervals on the 0.75 path."""

import argparse
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from boundary_reaction import dyadic
from closed_audit_pair import decision, first_work_difference
from closed_loading import (
    BASE_SHA,
    CAP_SHA,
    HERE,
    LEVELS,
    ORIGINAL,
    parent,
    read,
    require,
    save,
    sha,
)
from closed_proposal import configuration, input_hash
from native_opening import setup
from partial_origins import accepted_coordinates
from recontact_carry import load_values
from recontact_intervals import GRID, POINTS, STAGES, START, statuses
from recontact_windows import INDEX, status_groups
from work_origins import FIELD, PAIRS, allocate

OUT = HERE / "closed-work-gaps.json"
END = START + GRID
COUNT = len(STAGES) * GRID
TAIL = 240
ZONES = {
    "geostatic": (0, GRID),
    "shear": (GRID, 2 * GRID),
    "open": (2 * GRID, START),
    "all_open": (START, START + 228),
    "partial": (START + 228, START + 233),
    "closed_start": (START + 233, START + TAIL),
    "closed_tail": (START + TAIL, END),
    "reverse": (END, END + GRID),
    "reload": (END + GRID, END + 2 * GRID),
    "return": (END + 2 * GRID, COUNT),
}


def profile(times, interval, n, floor):
    """Use recorded step lengths, without interpolation at different interior points."""
    require(
        n in LEVELS and 1 <= interval <= GRID and floor > 0, "invalid step controls"
    )
    start = Fraction(interval - 1, GRID)
    stop = Fraction(interval, GRID)
    remaining = {
        Fraction(k, n)
        for k in range((interval - 1) * n // GRID + 1, interval * n // GRID + 1)
    }
    widths = []
    for t in times:
        end = Fraction(t)
        require(start < end <= stop, "unordered step")
        widths.append((end - start) * n)
        remaining.discard(end)
        start = end
    require(not remaining and start == stop, "skipped prescribed coordinate")
    require(all(float(w) == w for w in widths), "unrepresentable width")
    return {
        "steps": len(times),
        "widths_times_N": [float(w) for w in widths],
        "squared_width_per_floor": float(sum(w * w for w in widths) / floor),
    }


def steps(roots, runs, n, values):
    histories = []
    floors = []
    for j, (root, run) in enumerate(zip(roots, runs, strict=True)):
        folder = root / str(n)
        row = run["levels"][str(n)]
        file = folder / "input.json"
        expected = configuration(n, "capped") if j else setup(n)[0]
        require(
            read(file) == expected
            and sha(file) == row["receipt"]["input.json"] == input_hash(expected),
            "different reference configuration",
        )
        floor = expected["settings"]["boundary_refinements"]["recontact"][
            "minimum_contact_substeps"
        ]
        blocks = accepted_coordinates(folder / "dissipation.jsonl", row)[GRID:]
        require(
            sum(map(len, blocks)) == row["stages"][INDEX]["accepted"],
            "wrong recontact count",
        )
        histories.append([profile(ts, i, n, floor) for i, ts in enumerate(blocks, 1)])
        floors.append(floor)
    change = np.diff(values[1] - values[0], axis=0)
    rows = []
    for i, (before, after) in enumerate(zip(*histories, strict=True), 1):
        v = change[i - 1]
        if before["widths_times_N"] == after["widths_times_N"] and not v.any():
            continue
        rows.append(
            {
                "end": i,
                "baseline": before,
                "capped": after,
                "same_widths": before["widths_times_N"] == after["widths_times_N"],
                "work_mean": float(np.mean(v)),
                "positive": int((v > 0).sum()),
                "negative": int((v < 0).sum()),
            }
        )
    return {
        "floors": floors,
        "common": first_work_difference([r / str(n) for r in roots]),
        "intervals": rows,
    }


def split_change(work, unit, window):
    """Sum the contributions of each level, independently of the observation window."""
    require(window in ("recontact", "common"), "unknown observation window")
    stop = END if window == "recontact" else COUNT
    skip = START if window == "recontact" else 0
    data = np.zeros((2, 2, stop + 1, POINTS), dtype=object)
    data[:, :, 1:] = work[:, :, :stop]
    report, rows = allocate(data, unit, skip=skip)
    # In each zone count its increments once, then carry the last value
    # unchanged across every later observation. Compare with the suffix-sum
    # calculation, retaining the numerators as integers.
    a, b = data[:, 0, 1:] - data[:, 1, 1:]
    weights = a + b
    weights[:skip] = 0
    shift = data[1] - data[0]
    shift[1] = -shift[1]
    parts = {}
    for name, (left, right) in ZONES.items():
        if left >= stop:
            continue
        local = shift[:, left + 1 : right + 1] - shift[:, left : left + 1]
        at_end = local[:, -1]
        term = (local * weights[left:right]).sum(axis=1) + at_end * weights[right:].sum(
            axis=0
        )
        summed = term.sum(axis=1)
        for k in range(2):
            observed = math.fsum(r[k] for r in rows[left:right])
            require(
                math.isclose(
                    observed, summed[k] / (unit**2), rel_tol=1e-12, abs_tol=1e-28
                ),
                "unbalanced interval sums",
            )
        parts[name] = list(map(int, summed))
    exact = list(map(sum, zip(*parts.values(), strict=True)))
    require(
        exact == list(map(int, report["numerators"]["levels"]))
        and sum(exact) == int(report["numerators"]["total"]),
        "inconsistent attributed work",
    )
    return {
        "before": report["before"],
        "after": report["after"],
        "denominator_power": report["denominator_power"],
        "total": sum(exact),
        "levels": exact,
        "parts": parts,
    }


def partition(values, runs):
    require(
        values.shape == (2, 3, COUNT, POINTS) and np.isfinite(values).all(),
        "wrong work history",
    )
    work, unit = dyadic(values)
    records = {}
    for i, pair in enumerate(PAIRS):
        records[pair] = {}
        for window in ("recontact", "common"):
            item = split_change(work[:, i : i + 2], unit, window)
            for key, run in zip(("before", "after"), runs, strict=True):
                field = run["fields"][FIELD]
                metric = (
                    field[window] if window == "common" else field["by_stage"][window]
                )
                require(
                    math.isclose(item[key], metric[pair + "_norm"], rel_tol=1e-12),
                    "different original norm",
                )
            records[pair][window] = item
    return records


def measure(original, capped):
    source = parent()
    roots = (original, capped)
    runs = (read(ORIGINAL), source["capped"])
    gate = decision(*runs)
    require(
        all(source[k] == v for k, v in gate.items()), "different original comparison"
    )
    data = np.stack([load_values(*case) for case in zip(roots, runs, strict=True)])
    status = np.stack([statuses(*case) for case in zip(roots, runs, strict=True)])
    masks, contact = status_groups(status)
    require(
        np.array_equal(data[0, :, :START], data[1, :, :START])
        and np.array_equal(status[0], status[1])
        and np.array_equal(masks["all_open"], np.arange(GRID) < 228)
        and np.array_equal(masks["closed"], np.arange(GRID) >= 233),
        "different contact window",
    )
    return {
        "sources": [BASE_SHA, CAP_SHA],
        "contact": contact,
        "levels": {
            str(n): steps(roots, runs, n, data[:, i, START - 1 : END])
            for i, n in enumerate(LEVELS)
        },
        "work": partition(data, runs),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("original", type=Path)
    cli.add_argument("capped", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = measure(args.original, args.capped)
    if args.check:
        require(read(OUT) == result, "changed recontact accounting")
    else:
        save(OUT, result)
    for pair, records in result["work"].items():
        for window, item in records.items():
            scale = 1e12 / (2 ** item["denominator_power"])
            print(
                pair,
                window,
                round(item["total"] * scale, 5),
                {
                    k: [round(v * scale, 5) for v in terms]
                    for k, terms in item["parts"].items()
                    if any(terms)
                },
            )
