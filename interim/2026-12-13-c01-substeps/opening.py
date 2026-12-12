"""Recompute the 80% excursion with one quarter of the minimum global step."""

import argparse
from pathlib import Path

from transfer import transfer_case, verify
from uniform import HERE, LEVELS, read, require, run_case, sha


def changed(n):
    case = transfer_case(n)
    settings = case["settings"]
    require(settings["minimum_increment"] == 1 / (65536 * n), "wrong baseline minimum")
    settings["minimum_increment"] /= 4
    return case


def checked(work):
    build = verify(work)
    require(
        build == read(HERE / "current.json")["build"]
        and sha(work / "transfer.json") == sha(HERE / "transfer.json"),
        "different baseline",
    )
    return build


def location(work, n):
    return work / f"quarter-minimum-{n}"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("candidate", type=Path)
    cli.add_argument("n", type=int, choices=LEVELS)
    args = cli.parse_args()
    work = args.candidate.resolve()
    checked(work)
    path = location(work, args.n)
    run_case(work, path, changed(args.n))
    checked(work)
    print(args.n, read(path / "result.json")["complete"])
