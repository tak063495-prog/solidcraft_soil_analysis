"""Test one intermediate floor between C and D on the same 80% opening."""

import argparse
from pathlib import Path

from closing_refinement import (
    FLOOR,
    LEVELS,
    changed,
    checked_trial,
    compare_trial,
    destination,
)
from recontact_floor import same_prefix
from reload_pair_audit import stage_verdict
from uniform import HERE, read, require, run_case, save, sha

MID = HERE / "mid-reclosure.json"


def midpoint(n):
    case = changed(n)
    coarse = case["joint_system"]["global_step_control"]["path_error"][
        "minimum_contact_substeps"
    ]
    setting = case["settings"]["boundary_refinements"]["recontact"]
    require(
        n in LEVELS
        and setting == {"minimum_contact_substeps": 2 * coarse}
        and coarse == n // 32
        and n % 64 == 0,
        "nonintegral midpoint or unexpected parent",
    )
    setting["minimum_contact_substeps"] = (
        coarse + setting["minimum_contact_substeps"]
    ) // 2
    return case


def folder(work, n):
    return work / f"mid-reclosure-{n}"


def audit(work):
    prior = checked_trial(work, FLOOR)
    result = compare_trial(
        work, FLOOR, destination, midpoint, folder, "recontact", prior["driver_sha256"]
    )
    require(prior == checked_trial(work, FLOOR), "changed reference trace")
    return result


def checked_mid(work):
    baseline = checked_trial(work, FLOOR)
    data = read(MID)
    require(
        data["baseline_sha256"] == sha(FLOOR)
        and data["driver_sha256"] == baseline["driver_sha256"]
        and data["verdict"] == stage_verdict(data)
        and data["verdict"]["all_passed"],
        "different midpoint study",
    )
    for n in LEVELS:
        path = folder(work, n) / "input.json"
        require(
            read(path) == midpoint(n)
            and sha(path) == data["levels"][str(n)]["input_sha256"],
            "wrong midpoint input",
        )
        same_prefix(data["comparisons"][str(n)])
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    task = cli.add_mutually_exclusive_group(required=True)
    task.add_argument("--level", type=int, choices=LEVELS)
    task.add_argument("--audit", type=Path)
    args = cli.parse_args()
    work = args.work.resolve()
    if args.level:
        control = checked_trial(work, FLOOR)
        path = folder(work, args.level)
        run_case(work, path, midpoint(args.level))
        require(control == checked_trial(work, FLOOR), "changed reference trace")
        print(args.level, read(path / "result.json")["complete"], flush=True)
    else:
        summary = audit(work)
        save(args.audit, summary)
        print(summary["verdict"])
