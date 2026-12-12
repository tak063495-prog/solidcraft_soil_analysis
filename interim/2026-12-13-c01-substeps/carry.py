"""Attribute signed slip differences to the history at the end of recontact."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from uniform import ROUTES, LEVELS, read, require, save, sha, level_dir
from assess import History, GRID, STAGES, metric
from profiles import consistent

INDEX = STAGES.index("recontact")
END = (INDEX + 1) * GRID


def decompose(arrays):
    # Signed dot product of successive deviations A and B. Expand
    # (A0+dA).(B0+dB) without interpolating states or solving a new path.
    a, b, c = arrays
    require(a.shape == b.shape == c.shape and len(a) == 7 * GRID, "incomplete path")
    x = (a - b).reshape(len(a), 32, -1)
    y = (b - c).reshape(len(a), 32, -1)
    scale = float(np.linalg.norm(x) * np.linalg.norm(y))
    require(scale > 0 and math.isfinite(scale), "direction undefined")
    by_point = (x * y).sum(axis=(0, 2)) / scale
    x0, y0 = x[END - 1], y[END - 1]
    dx = x[END:] - x0
    dy = y[END:] - y0
    terms = dict(
        prior_through_recontact=float((x[:END] * y[:END]).sum() / scale),
        carried_both=float(len(dx) * (x0 * y0).sum() / scale),
        carried_first_change_second=float((x0 * dy).sum() / scale),
        change_first_carried_second=float((dx * y0).sum() / scale),
        changed_both=float((dx * dy).sum() / scale),
    )
    cosine = float(np.vdot(x, y) / scale)
    for total in [math.fsum(terms.values()), math.fsum(by_point)]:
        require(abs(cosine - total) < 1e-12, "signed decomposition")
    return dict(
        cosine=cosine,
        by_point=by_point.tolist(),
        terms=terms,
        most_negative_point=int(np.argmin(by_point)),
    )


def first_increase(folder, level, point):
    path = folder / "dissipation.jsonl"
    require(sha(path) == level["dissipation_sha256"], "wrong dissipation history")
    values = [
        (t if stage == INDEX else 0.0, v[point])
        for stage, t, v in map(json.loads, path.read_bytes().splitlines())
        if stage == INDEX or (stage == INDEX - 1 and t == 1)
    ]
    require(
        len(values) == level["stages"][INDEX]["accepted"] + 1 and values[0][0] == 0,
        "missing accepted record",
    )
    for i, (left, right) in enumerate(zip(values, values[1:])):
        if right[1] > left[1]:
            return dict(
                accepted_from=left[0],
                accepted_to=right[0],
                step=i + 1,
                increase_kpa_m=right[1] - left[1],
            )
    raise ValueError("no observed positive increment")


def explain(work, refined=False):
    path = work / ("refined.json" if refined else "report.json")
    summary = read(path)
    routes = {}
    for route in ROUTES:
        row = summary["routes"][route]
        levels = row["levels"]
        histories = []
        for n in LEVELS:
            folder = level_dir(work, route, n, refined)
            rec = levels[str(n)]
            h = History(folder / "fields", "native", GRID, rec["stages"])
            require(
                h.meta == rec["fields"] and rec["complete"], "incomplete field history"
            )
            histories.append(h)
        fields = {}
        for name in ("plastic_slip", "accumulated"):
            arrays = [h.grid(name, GRID) for h in histories]
            consistent(metric(name, *arrays), row["fields"][name]["common"])
            fields[name] = decompose(arrays)
        pt = fields["plastic_slip"]["most_negative_point"]
        window = slice(INDEX * GRID, END)
        statuses = [h.grid("contact_status", GRID)[window, pt] for h in histories]
        require(
            all(np.array_equal(statuses[0], s) for s in statuses),
            "different sampled classifications",
        )
        transitions = np.flatnonzero((statuses[0][:-1] == 0) & (statuses[0][1:] != 0))
        require(len(transitions) == 1, "need one sampled open to closed transition")
        ix = int(transitions[0]) + 1
        positions = {}
        for offset in (ix - 1, ix, GRID - 1):
            u = np.stack(
                [h.grid("plastic_slip", GRID)[window, pt][offset] for h in histories]
            )
            positions[str(offset + 1)] = dict(
                status=int(statuses[0][offset]),
                values_m=u.tolist(),
                coarse_difference_m=(u[0] - u[1]).tolist(),
                fine_difference_m=(u[1] - u[2]).tolist(),
            )
        intervals = {
            str(n): first_increase(
                level_dir(work, route, n, refined), levels[str(n)], pt
            )
            for n in LEVELS
        }
        routes[route] = dict(
            fields=fields,
            point=pt,
            first_sample_closed=ix + 1,
            samples=positions,
            first_dissipation_increase=intervals,
        )
    return dict(study_sha256=sha(path), routes=routes)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--refine-local", action="store_true")
    args = cli.parse_args()
    save(args.output, explain(args.work, args.refine_local))
