"""Test the smaller minimum increment on the two unchanged C-01 paths."""

import argparse
from pathlib import Path

from assess import CATEGORIES, GRID, audit_case, score
from current_audit import change, replay
from opening import checked
from roots_audit import audit_trace
from uniform import (
    HERE,
    LEVELS,
    ROUTES,
    level_dir,
    original,
    path_case,
    read,
    require,
    run_case,
    save,
    sha,
)


def proposed(route, n):
    case = path_case(route, n, refine_local=True)
    minimum = case["settings"]["minimum_increment"]
    require(minimum == 1 / (65536 * n), "wrong reference minimum")
    case["settings"]["minimum_increment"] = minimum / 4
    return case


def destination(work, route, n):
    require(route in ROUTES and n in LEVELS, "unplanned route")
    return work / f"quarter-{route}-{n}"


def reference(work, route, n):
    source = read(HERE / "current.json")["routes"][route]["levels"][str(n)]
    base = level_dir(work, route, n, True)
    require(
        sha(base / "input.json") == source["input_sha256"]
        and read(base / "input.json") == path_case(route, n, refine_local=True),
        "different control",
    )
    return source, replay(base, source)


def solve(work, route, n):
    checked(work)
    reference(work, route, n)
    trial = destination(work, route, n)
    run_case(work, trial, proposed(route, n))
    checked(work)
    print(route, n, read(trial / "result.json")["complete"], flush=True)


def exceptions(report):
    return {
        field: [
            stage for stage, metric in entry["by_stage"].items() if not metric["meets"]
        ]
        for field, entry in report["fields"].items()
        if any(not metric["meets"] for metric in entry["by_stage"].values())
    }


def measure(work):
    build = checked(work)
    results = {}
    for route in ROUTES:
        histories = []
        levels = {}
        differences = {}
        for n in LEVELS:
            control, old = reference(work, route, n)
            path = destination(work, route, n)
            row, current = audit_case(path, n, proposed(route, n), original(route, n))
            require(
                row["source_sha256"] == control["source_sha256"],
                "different parent case",
            )
            row["closing_audit"] = audit_trace(path, row["trace_sha256"])
            levels[str(n)] = row
            histories.append(current)
            if current.count:
                differences[str(n)] = {
                    k: change(
                        old.grid(k, GRID)[: current.count],
                        current.grid(k, GRID),
                        k in CATEGORIES,
                    )
                    for k in old.meta["fields"]
                }
        summary = score(histories)
        prior = read(HERE / "current.json")["routes"][route]
        results[route] = {
            "levels": levels,
            "changes": differences,
            "original_exceptions": exceptions(prior),
            "observed_exceptions": exceptions(summary),
            **summary,
        }
    require(build == checked(work), "build changed")
    return {
        "reference_sha256": sha(HERE / "current.json"),
        "driver_sha256": build["driver_sha256"],
        "minimum_divisor": 4,
        "routes": results,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    command = cli.add_subparsers(dest="action", required=True)
    run = command.add_parser("run")
    run.add_argument("route", choices=ROUTES)
    run.add_argument("n", type=int, choices=LEVELS)
    audit = command.add_parser("audit")
    audit.add_argument("output", type=Path)
    args = cli.parse_args()
    work = args.work.resolve()
    if args.action == "run":
        solve(work, args.route, args.n)
    else:
        save(args.output, measure(work))
