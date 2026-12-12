"""Replay both original excursions for the distance-only candidate."""

import argparse
from pathlib import Path

from assess import measure_routes
from current_audit import compare
from factors import confirm
from roots_audit import audit_trace
from uniform import HERE, LEVELS, ROUTES, level_dir, read, require, save, sha


def study(candidate, work):
    build = confirm(candidate, work, "distance")
    control = candidate / "refined.json"
    transfer = work / "paired-changes.json"
    prior = read(control)
    reduced = read(transfer)
    require(
        read(candidate / "build.json") == prior["build"]
        and prior["build"]["compiled"]
        == read(HERE / "current.json")["build"]["compiled"]
        and reduced["mode"] == "distance"
        and build == reduced["build"]
        and reduced["candidate_sha256"] == sha(candidate / "transfer.json"),
        "wrong paired comparison",
    )
    result = measure_routes(work, build, refine_local=True)
    for key in ("mesh_sha256", "ground_sha256", "independent_limits"):
        require(result[key] == prior[key], "changed " + key)
    result["local_floor_by_level"] = {str(n): n // 32 for n in LEVELS}
    require(
        result["local_floor_by_level"] == prior["local_floor_by_level"],
        "local refinement",
    )
    result["both_sha256"] = sha(control)
    result["distance_sha256"] = sha(transfer)
    for route in ROUTES:
        current = result["routes"][route]
        current["changes_from_both"] = {}
        for n in LEVELS:
            old, new = [level_dir(base, route, n, True) for base in (candidate, work)]
            left = prior["routes"][route]["levels"][str(n)]
            right = current["levels"][str(n)]
            right["closing_audit"] = audit_trace(
                new, right["trace_sha256"], one_sided=False
            )
            current["changes_from_both"][str(n)] = compare(old, new, left, right)
    require(build == confirm(candidate, work, "distance"), "changed build")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    candidate, work = args.candidate.resolve(), args.work.resolve()
    save(work / "distance-paths.json", study(candidate, work))
