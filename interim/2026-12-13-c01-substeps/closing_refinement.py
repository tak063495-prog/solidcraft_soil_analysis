"""Increase the reclosure substep floor alone, retaining experiment D through opening."""

import argparse
from pathlib import Path

from recontact_analysis import FLOOR
from recontact_floor import changed, checked_trial, compare_trial, destination
from uniform import LEVELS, read, require, run_case, save


def refined(n):
    case = changed(n)
    refinements = case["settings"]["boundary_refinements"]
    require(
        n in LEVELS
        and refinements["recontact"] == {"minimum_contact_substeps": n // 16}
        and set(refinements["open"]) == {"minimum_increment"}
        and "shear" not in refinements,
        "wrong baseline for closing refinement",
    )
    refinements["recontact"]["minimum_contact_substeps"] = n // 8
    return case


def folder(work, n):
    return work / f"closing-refinement-{n}"


def audit(work):
    prior = checked_trial(work, FLOOR)
    result = compare_trial(
        work,
        FLOOR,
        destination,
        refined,
        folder,
        "recontact",
        prior["driver_sha256"],
    )
    require(prior == checked_trial(work, FLOOR), "changed trial D")
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    what = cli.add_mutually_exclusive_group(required=True)
    what.add_argument("--level", type=int, choices=LEVELS)
    what.add_argument("--audit", type=Path)
    args = cli.parse_args()
    root = args.work.resolve()
    if args.level:
        baseline = checked_trial(root, FLOOR)
        path = folder(root, args.level)
        run_case(root, path, refined(args.level))
        require(baseline == checked_trial(root, FLOOR), "changed trial D")
        print(args.level, read(path / "result.json")["complete"], flush=True)
    else:
        summary = audit(root)
        save(args.audit, summary)
        print(summary["verdict"])
