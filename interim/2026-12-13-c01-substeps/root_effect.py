"""Compare one paired path without assuming that the other levels have finished."""

import argparse
from collections import Counter
from pathlib import Path

from assess import STAGES, audit
from closure_delta import differences
from roots_audit import audit_trace, check_patch
from uniform import LEVELS, ROUTES, binary, level_dir, read, require, save, sha


def change(old, new):
    require(old["stage"] == new["stage"], "different stages")
    rows = {}
    for label, record in (("before", old), ("after", new)):
        accepted = record["accepted"]
        attempts = record["attempts"]
        require(
            0 < accepted <= attempts and record["last_accepted"] == 1, "failed stage"
        )
        rows[label] = {
            "accepted": accepted,
            "attempts": attempts,
            "rejected": attempts - accepted,
        }
    rows["delta"] = {k: rows["after"][k] - rows["before"][k] for k in rows["before"]}
    return rows


def changes(old, new):
    require(old["complete"] and new["complete"], "incomplete pair")
    for key in ("input_sha256", "source_sha256"):
        require(old[key] == new[key], "different inputs")
    for row in (old, new):
        require([s["stage"] for s in row["stages"]] == list(STAGES), "stage inventory")
        for key in ("accepted", "attempts"):
            require(sum(s[key] for s in row["stages"]) == row[key], "stage counts")
    return {
        a["stage"]: change(a, b)
        for a, b in zip(old["stages"], new["stages"], strict=True)
    }


def compare(base, work, route, level):
    check_patch(base, work)
    prior = read(base / "refined.json")
    source = read(work / "build.json")
    require(
        source["proposal"] == "same_side_closing"
        and source["refined_sha256"] == sha(base / "refined.json"),
        "different study",
    )
    for folder, meta in ((base, prior["build"]), (work, source)):
        require(sha(binary(folder)) == meta["driver_sha256"], "wrong binary")
        require(
            all(
                sha(folder / name) == digest
                for name, digest in meta["compiled"].items()
            ),
            "wrong source",
        )
    old, left = audit(base, route, level, refine_local=True)
    new, right = audit(work, route, level, refine_local=True)
    require(old == prior["routes"][route]["levels"][str(level)], "changed baseline")
    per_stage = changes(old, new)
    replay = audit_trace(level_dir(work, route, level, True), new["trace_sha256"])
    accepted = replay["accepted"]
    require(
        accepted
        and all(
            not a["candidate"] and a["edge_distance"] <= replay["minimum"]
            for a in accepted
        ),
        "unresolved accepted crossing",
    )
    return {
        "route": route,
        "level": level,
        "input_sha256": new["input_sha256"],
        "reference_sha256": source["refined_sha256"],
        "build_sha256": sha(work / "build.json"),
        "result_sha256": new["result_sha256"],
        "trace_sha256": new["trace_sha256"],
        "force_residual_ratio_max": new["reassembly"]["maxima"]["force_residual_ratio"],
        "stages": per_stage,
        "crossing_observations": replay["counts"],
        "accepted_crossings": dict(Counter(a["stage"] for a in accepted)),
        "maximum_edge_distance": max(a["edge_distance"] for a in accepted),
        "minimum_increment": replay["minimum"],
        "delta": differences(left, right),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("route", choices=ROUTES)
    cli.add_argument("level", choices=LEVELS, type=int)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    save(args.output, compare(args.base, args.work, args.route, args.level))
