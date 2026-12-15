"""Locate the increments that change a later observed C-01 dissipation gap."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from boundary_reaction import dyadic
from closed_loading import BASE_SHA, HERE, LEVELS, ORIGINAL, read, require, save, sha
from closed_work_gaps import (
    COUNT,
    FIELD,
    GRID,
    PAIRS,
    POINTS,
    STAGES,
    ZONES,
    profile,
    split_change,
)
from recontact_bridge import PIN, SOURCE, reference
from recontact_carry import load_values
from shear_history import compress

OUT = HERE / "work-attribution.json"
SPLIT = 3 * GRID


def widths(folder, run):
    data = {}
    for n in LEVELS:
        row = run["levels"][str(n)]
        path = folder / str(n) / "dissipation.jsonl"
        require(sha(path) == row["receipt"]["dissipation.jsonl"], "wrong work history")
        bins = [[] for _ in range(COUNT)]
        with path.open("rb") as f:
            for line in f:
                j, t, _ = json.loads(line)
                require(
                    0 <= j < len(STAGES) and 0 < t <= 1, "wrong accepted coordinate"
                )
                bins[j * GRID + math.ceil(t * GRID) - 1].append(t)
        stages = {}
        for j, name in enumerate(STAGES):
            intervals = [
                profile(ts, i, n, 1)["widths_times_N"]
                for i, ts in enumerate(bins[j * GRID : (j + 1) * GRID], 1)
            ]
            require(
                sum(map(len, intervals)) == row["stages"][j]["accepted"],
                "wrong accepted count",
            )
            if j >= SPLIT // GRID:
                stages[name] = compress(intervals)
        data[str(n)] = stages
    return data


def entries(data, zones, observations):
    """Each cell is one source interval group's contribution in one observation window."""
    require(
        data.dtype == object
        and data.ndim == 4
        and data.shape[:2] == (2, 2)
        and data.shape[2] > 0
        and data.shape[3] > 0,
        "wrong pair shape",
    )
    count = data.shape[2]
    for ranges in (zones, observations):
        end = 0
        for a, b in ranges.values():
            require(a == end and a < b <= count, "overlap or missing interval")
            end = b
        require(end == count, "incomplete intervals")
    original, new = data[:, 0] - data[:, 1]
    weight = original + new
    step = np.diff(data[1] - data[0], axis=1, prepend=0)
    step[1] *= -1
    # At an observation, sum only previous and current increments from each source.
    cells = {}
    for name, (a, b) in zones.items():
        cumulative = np.cumsum(step[:, a:b], axis=1)
        row = {}
        for stage, (left, right) in observations.items():
            if right <= a:
                continue
            x = max(left, a)
            y = min(right, b)
            contributions = np.zeros(2, dtype=object)
            if x < y:
                contributions += (cumulative[:, x - a : y - a] * weight[x:y]).sum(
                    axis=(1, 2)
                )
            if right > b:
                contributions += (
                    cumulative[:, -1] * weight[max(b, left) : right].sum(axis=0)
                ).sum(axis=1)
            row[stage] = list(map(int, contributions))
        cells[name] = row
    visible = {}
    for stage, (l, r) in observations.items():
        total = int((new[l:r] ** 2 - original[l:r] ** 2).sum())
        require(
            total == sum(sum(row.get(stage, ())) for row in cells.values()),
            "different observed changes",
        )
        visible[stage] = total
    return cells, visible


def compare(values, runs):
    require(
        values.shape == (2, 3, COUNT, POINTS) and len(runs) == 2,
        "expected two completed triplets",
    )
    work, unit = dyadic(values)
    stages = {name: (i * GRID, (i + 1) * GRID) for i, name in enumerate(STAGES)}
    result = {}
    for i, pair in enumerate(PAIRS):
        selected = work[:, i : i + 2]
        cells, visible = entries(selected, ZONES, stages)
        whole = split_change(selected, unit, "common")
        contact = split_change(selected, unit, "recontact")
        require(
            whole["denominator_power"]
            == contact["denominator_power"]
            == (unit**2).bit_length() - 1
            and whole["total"] == sum(visible.values())
            and contact["total"] == visible["recontact"],
            "wrong total",
        )
        for zone, row in cells.items():
            require(
                list(map(sum, zip(*row.values(), strict=True))) == whole["parts"][zone]
                and row.get("recontact") == contact["parts"].get(zone),
                "wrong source sum",
            )
        for stage in stages:
            before, after = [
                r["fields"][FIELD]["by_stage"][stage][pair + "_norm"] ** 2 for r in runs
            ]
            require(
                abs(visible[stage] / unit**2 - (after - before))
                <= 1e-12 * (after + before),
                "different stage gap",
            )
        for j, k in enumerate(("before", "after")):
            ref = runs[j]["fields"][FIELD]["common"][pair + "_norm"]
            require(math.isclose(ref, whole[k], rel_tol=1e-12), "different total gap")
        result[pair] = {"common": whole, "observed": visible, "sources": cells}
    return result


def study(original, root):
    restored, _ = reference()
    trials = {
        "baseline": read(ORIGINAL),
        "uniform": read(SOURCE)["cases"]["uniform"]["trial"],
        "restored": restored,
    }
    data = {}
    accepted = {}
    for name, trial in trials.items():
        folder = original if name == "baseline" else root / name
        data[name] = load_values(folder, trial)
        accepted[name] = widths(folder, trial)
    require(
        np.array_equal(data["uniform"][:, : 4 * GRID], data["restored"][:, : 4 * GRID]),
        "different recontact",
    )
    comparisons = {}
    for old, new in (
        ("baseline", "restored"),
        ("baseline", "uniform"),
        ("uniform", "restored"),
    ):
        comparisons[f"{old}_to_{new}"] = compare(
            np.stack([data[old], data[new]]), (trials[old], trials[new])
        )
    return {
        "sources": [BASE_SHA, PIN],
        "widths_times_N": accepted,
        "comparisons": comparisons,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("original", type=Path)
    p.add_argument("root", type=Path)
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    report = study(a.original, a.root)
    if a.check:
        require(report == read(OUT), "different attribution")
    else:
        save(OUT, report)
    for name, result in report["comparisons"].items():
        common = result["coarse"]["common"]
        print(name, common["total"] / 2 ** common["denominator_power"])
