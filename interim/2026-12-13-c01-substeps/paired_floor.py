"""Apply the same contact integration floor on the opening and closing branches."""

import argparse
from pathlib import Path

from recontact_analysis import FLOOR
from recontact_floor import changed, checked_trial, compare_trial, destination
from uniform import LEVELS, read, require, run_case, save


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


def audit(work):
    prior = checked_trial(work, FLOOR)
    result = compare_trial(
        work, FLOOR, destination, paired, output, "open", prior["driver_sha256"]
    )
    require(prior == checked_trial(work, FLOOR), "changed comparison")
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cmd = cli.add_mutually_exclusive_group(required=True)
    cmd.add_argument("--level", type=int, choices=LEVELS)
    cmd.add_argument("--audit", type=Path)
    args = cli.parse_args()
    root = args.work.resolve()
    if args.level:
        prior = checked_trial(root, FLOOR)
        path = output(root, args.level)
        run_case(root, path, paired(args.level))
        require(prior == checked_trial(root, FLOOR), "changed comparison")
        print(args.level, read(path / "result.json")["complete"], flush=True)
    else:
        report = audit(root)
        save(args.audit, report)
        print(report["verdict"])
