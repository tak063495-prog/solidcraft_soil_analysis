"""Apply the same contact integration floor on the opening and closing branches."""

import argparse
from pathlib import Path

from recontact_analysis import FLOOR
from recontact_floor import (
    changed,
    checked_trial,
    compare_trial,
    destination,
    same_prefix,
)
from reload_pair_audit import stage_verdict
from uniform import HERE, LEVELS, read, require, run_case, save, sha

PAIRED = HERE / "paired-floor.json"


def paired(n):
    case = changed(n)
    refinements = case["settings"]["boundary_refinements"]
    floor = refinements["recontact"]["minimum_contact_substeps"]
    require(
        set(refinements["open"]) == {"minimum_increment"}
        and floor == n // 16
        and case["stages"][1]["name"] == "open",
        "unexpected opening controls",
    )
    refinements["open"]["minimum_contact_substeps"] = floor
    return case


def output(work, n):
    return work / f"paired-floor-{n}"


def checked_pair(work):
    prior = checked_trial(work, FLOOR)
    data = read(PAIRED)
    require(
        data["driver_sha256"] == prior["driver_sha256"]
        and data["baseline_sha256"] == sha(FLOOR)
        and data["verdict"] == stage_verdict(data)
        and data["verdict"]["complete"],
        "inconsistent paired experiment",
    )
    for n in LEVELS:
        p = output(work, n) / "input.json"
        require(
            read(p) == paired(n) and sha(p) == data["levels"][str(n)]["input_sha256"],
            "unexpected paired input",
        )
        same_prefix(data["comparisons"][str(n)], "open")
    return data


def with_shear(n):
    case = paired(n)
    refinements = case["settings"]["boundary_refinements"]
    require(
        "shear" not in refinements and case["stages"][0]["name"] == "shear",
        "wrong shear controls",
    )
    refinements["shear"] = {"minimum_contact_substeps": n // 16}
    return case


def shear_output(work, n):
    return work / f"loading-floor-{n}"


def audit(work, *, include_shear=False):
    if include_shear:
        prior = checked_pair(work)
        result = compare_trial(
            work,
            PAIRED,
            output,
            with_shear,
            shear_output,
            "shear",
            prior["driver_sha256"],
        )
        require(prior == checked_pair(work), "changed paired trial")
        return result
    prior = checked_trial(work, FLOOR)
    result = compare_trial(
        work, FLOOR, destination, paired, output, "open", prior["driver_sha256"]
    )
    require(prior == checked_trial(work, FLOOR), "changed comparison")
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument(
        "--include-shear",
        action="store_true",
        help="apply the same floor from the shear stage onward through reclosure",
    )
    cmd = cli.add_mutually_exclusive_group(required=True)
    cmd.add_argument("--level", type=int, choices=LEVELS)
    cmd.add_argument("--audit", type=Path)
    args = cli.parse_args()
    root = args.work.resolve()
    if args.level:
        if args.include_shear:
            check, where, inputs = checked_pair, shear_output, with_shear
        else:
            check, where, inputs = lambda w: checked_trial(w, FLOOR), output, paired
        prior = check(root)
        path = where(root, args.level)
        run_case(root, path, inputs(args.level))
        require(prior == check(root), "changed comparison")
        print(args.level, read(path / "result.json")["complete"], flush=True)
    else:
        report = audit(root, include_shear=args.include_shear)
        save(args.audit, report)
        print(report["verdict"])
