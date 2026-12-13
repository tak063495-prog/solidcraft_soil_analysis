"""Apply the frozen midpoint schedule to a previously unused 90% opening."""

import argparse
from pathlib import Path

from mid_reclosure import LEVELS, MID, checked_mid, folder, midpoint
from recontact_floor import compare_trial
from uniform import read, require, run_case, save, sha

MIDPOINT_SHA256 = "1e712bb626712bfe609ee8af572a26d8f006d440a2b3817245ad51e485f88070"


def opening(n):
    case = midpoint(n)
    stage = case["stages"][1]
    require(
        stage
        == {
            "kind": "boundary",
            "name": "open",
            "target_factor": 0.8,
            "initial_increment": 1 / n,
        },
        "wrong opening",
    )
    stage["target_factor"] = 0.9
    return case


def location(work, n):
    return work / f"opening-90-{n}"


def baseline(work):
    require(sha(MID) == MIDPOINT_SHA256, "changed midpoint evidence")
    return checked_mid(work)


def audit(work):
    prior = baseline(work)
    result = compare_trial(
        work, MID, folder, opening, location, "open", prior["driver_sha256"]
    )
    require(prior == baseline(work), "changed baseline")
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    task = cli.add_mutually_exclusive_group(required=True)
    task.add_argument("--level", type=int, choices=LEVELS)
    task.add_argument("--audit", type=Path)
    args = cli.parse_args()
    work = args.work.resolve()
    if args.level:
        prior = baseline(work)
        target = location(work, args.level)
        run_case(work, target, opening(args.level))
        require(prior == baseline(work), "changed baseline")
        print(args.level, read(target / "result.json")["complete"], flush=True)
    else:
        data = audit(work)
        save(args.audit, data)
        print(data["verdict"])
