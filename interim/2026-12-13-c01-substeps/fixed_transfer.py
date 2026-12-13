"""Check the same 3N/64 midpoint settings on both original full-opening paths."""

import argparse
from pathlib import Path

from assess import audit_case, score
from boundary_audit import contrast
from recontact_floor import same_prefix
from reload_pair import alternate
from reload_pair_audit import stage_verdict
from roots_audit import audit_trace
from uniform import (
    HERE,
    LEVELS,
    original,
    path_case,
    read,
    require,
    run_case,
    save,
    sha,
)
from validation_opening import MID, baseline, location, opening

NINETY = HERE / "opening-90.json"
NINETY_SHA = "f9eb39ea26a1f3da05e03ff6eef956c47c8e6cfe51ebdeae6e9e73009aaeb5fd"
ROUTES = ("original", "alternate")


def validated(work):
    pinned = baseline(work)
    data = read(NINETY)
    require(
        sha(NINETY) == NINETY_SHA
        and data["driver_sha256"] == pinned["driver_sha256"]
        and data["baseline_sha256"] == sha(MID)
        and data["verdict"] == stage_verdict(data)
        and data["verdict"]["complete"],
        "different 90% run",
    )
    for n in LEVELS:
        file = location(work, n) / "input.json"
        require(
            read(file) == opening(n)
            and sha(file) == data["levels"][str(n)]["input_sha256"],
            "different opening",
        )
        same_prefix(data["comparisons"][str(n)], "open")
    return data


def case(route, n):
    require(route in ROUTES and n in LEVELS, "unplanned path")
    config = opening(n)
    config["stages"][1]["target_factor"] = 1.0
    if route == "alternate":
        config["stages"][3]["target_factor"] = -0.075
        config["stages"][4]["target_factor"] = 0.06
    prescribed = (
        alternate(n)
        if route == "alternate"
        else path_case("original", n, refine_local=True)
    )
    prescribed["settings"]["boundary_refinements"] = {
        "open": {"minimum_increment": 1 / (262144 * n)},
        "recontact": {"minimum_contact_substeps": 3 * n // 64},
        "reload": {"minimum_contact_substeps": n // 16},
    }
    prescribed["settings"]["mc_seed_void_ratio"] = True
    prescribed["joint_system"]["global_step_control"]["path_error"][
        "one_sided_reclosure"
    ] = True
    require(config == prescribed, "unintended setting or load")
    return config


def folder(work, route, n):
    return work / f"fixed-transfer-{route}-{n}"


def measure(work, route):
    prior = validated(work)
    histories = []
    levels = {}
    comparisons = {}
    for n in LEVELS:
        p = folder(work, route, n)
        item, h = audit_case(p, n, case(route, n), original(route, n))
        item["closing_audit"] = audit_trace(p, item["trace_sha256"])
        key = str(n)
        diff = contrast(location(work, n), prior["levels"][key], p, item, h)
        same_prefix(diff, "open")
        levels[key] = item
        histories.append(h)
        comparisons[key] = diff
    report = {
        "route": route,
        "baseline_sha256": sha(NINETY),
        "driver_sha256": prior["driver_sha256"],
        "levels": levels,
        "comparisons": comparisons,
        **score(histories),
    }
    report["verdict"] = stage_verdict(report)
    require(validated(work) == prior, "changed control")
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("route", choices=ROUTES)
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--level", type=int, choices=LEVELS)
    group.add_argument("--audit", type=Path)
    args = cli.parse_args()
    work = args.work.resolve()
    if args.level:
        control = validated(work)
        output = folder(work, args.route, args.level)
        run_case(work, output, case(args.route, args.level))
        require(control == validated(work), "baseline changed")
        print(
            args.route, args.level, read(output / "result.json")["complete"], flush=True
        )
    else:
        report = measure(work, args.route)
        save(args.audit, report)
        print(report["verdict"])
