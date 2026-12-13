"""Render the audited recontact measurements without copying unrelated histories."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from local_work_audit import (
    COMPONENTS,
    GRID,
    HERE,
    LEVELS,
    POINTS,
    audit,
    read,
    require,
    sha,
)

TEMPLATE = HERE / "local-work.template.html"
COLUMNS = (
    "work_delta_uJ_m2",
    "pressure_delta_uJ_m2",
    "mean_delta_uJ_m2",
    "remainder_delta_uJ_m2",
    "slip_delta_nm",
    "control_segments",
    "weighted_segments",
)


def summarize(series, first):
    require(
        series.shape == (2, GRID + 1, POINTS, 8)
        and np.isfinite(series).all()
        and 1 <= first <= GRID
        and np.array_equal(series[0, :first], series[1, :first]),
        "not the same opening",
    )
    diff = (series[1, first:] - series[0, first:]) * 1e9
    counts = np.diff(series[:, first - 1 :, :, 7], axis=1)
    require(
        np.all(counts >= 0) and np.array_equal(counts, np.floor(counts)),
        "invalid counts",
    )
    # Each work channel is in kPa m, i.e. 10^9 microjoules per square metre.
    return [
        [
            [
                float(v[6]),
                float(v[1]),
                float(v[0]),
                math.fsum((v[6], -v[1], -v[0])),
                float(v[5]),
                int(counts[0, j, i]),
                int(counts[1, j, i]),
            ]
            for i, v in enumerate(row)
        ]
        for j, row in enumerate(diff)
    ]


def payload(samples, report):
    ref = read(HERE / "work-split.json")["routes"]["opening-75"]
    first = ref["first_closed"]
    require(
        set(samples) == set(LEVELS) and report["components"] == list(COMPONENTS),
        "missing levels",
    )
    data = {
        "schema": "c01-local-work/1",
        "start": first,
        "end": GRID,
        "columns": list(COLUMNS),
        "levels": {str(n): summarize(samples[n], first) for n in LEVELS},
        "comparisons": {},
    }
    for name, item in report["pairs"].items():
        require(
            item["squared_change"] == ref["pairs"][name]["squared_change"]
            and math.isclose(
                math.fsum(item["terms"]), item["squared_change"], rel_tol=1e-13
            ),
            "inconsistent work",
        )
        data["comparisons"][name] = {
            "total": item["squared_change"] * 1e12,
            "pressure": item["terms"][1] * 1e12,
            "norms": [x * 1e6 for x in item["norms"]],
        }
    return data


def render(data):
    html = TEMPLATE.read_text(encoding="utf8")
    require(html.count("__DATA__") == 1, "invalid template")
    body = json.dumps(data, allow_nan=False, separators=(",", ":")).replace(
        "<", "\\u003c"
    )
    return html.replace("__DATA__", body).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("work", "control", "weighted", "report", "output"):
        cli.add_argument(k, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    rows = {}
    report = audit(
        args.work.resolve(), args.control, args.weighted, LEVELS, samples=rows
    )
    require(report == read(args.report), "changed evidence")
    data = payload(rows, report)
    data["report_sha256"] = sha(args.report)
    raw = render(data)
    if args.check:
        require(raw == args.output.read_bytes(), "different page")
    else:
        with args.output.open("xb") as f:
            f.write(raw)
    print(len(rows), "levels", GRID - data["start"] + 1, "intervals", POINTS, "points")
