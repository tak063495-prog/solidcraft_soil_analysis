"""Audit simultaneous local refinement together with the closure cutback."""

import argparse
from pathlib import Path

from assess import all_paths
from closure import trace
from uniform import LEVELS, ROUTES, level_dir, read, require, save, sha


def check_pair(row, fixed, prior):
    require(row["input_sha256"] == prior["input_sha256"], "unmatched closure input")
    require(row["source_sha256"] == fixed["source_sha256"], "different path source")


def compare(base, work):
    result = all_paths(work, refine_local=True)
    paired = read(base / "refined.json")
    fixed = read(work / "report.json")
    require(
        result["build"]["baseline_sha256"]
        == paired["fixed_sha256"]
        == sha(base / "report.json")
        and result["build"]["closure_width_ratio"] == 1 / 64,
        "unmatched reference",
    )
    require(
        result["local_floor_by_level"] == paired["local_floor_by_level"],
        "local partitions",
    )
    result["without_closure_sha256"] = sha(base / "refined.json")
    for route in ROUTES:
        for n in LEVELS:
            row = result["routes"][route]["levels"][str(n)]
            control = fixed["routes"][route]["levels"][str(n)]
            prior = paired["routes"][route]["levels"][str(n)]
            check_pair(row, control, prior)
            row["crossing_audit"] = trace(level_dir(work, route, n, True), n)
            if n == 1024:
                require(row == control, "nonidentical shared finest solution")
    save(work / "refined.json", result)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=Path)
    cli.add_argument("work", type=Path)
    args = cli.parse_args()
    compare(args.base, args.work)
