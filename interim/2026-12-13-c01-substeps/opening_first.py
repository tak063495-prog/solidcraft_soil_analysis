"""Explain the first distinct accepted/rejected trial on each opening path."""

import argparse
import json
from pathlib import Path

from opening import checked, location
from transfer import folder
from uniform import HERE, LEVELS, read, require, save, sha


def first(a, b, n):
    for index, (old, new) in enumerate(zip(a, b)):
        if old == new:
            continue
        old, new = json.loads(old), json.loads(new)
        require(
            all(old[k] == new[k] for k in ("stage", "from", "to"))
            and old["stage"] == "open",
            "different trial origin",
        )
        require(
            old["accepted"]
            and not old["rolled_back"]
            and not new["accepted"]
            and new["rolled_back"]
            and new["reason"] == "joint_global_path_error_cutback",
            "unexpected decision",
        )
        x, y = old["path"], new["path"]
        require(
            x["event"] is None
            and y["event"] is not None
            and not x["rejected"]
            and y["rejected"],
            "no new proposal",
        )
        require(
            all(
                x[k] == y[k]
                for k in (
                    "masks",
                    "midpoint",
                    "slip",
                    "work",
                    "slip_budget",
                    "work_budget",
                    "rebalance",
                )
            ),
            "changed local solution",
        )
        t, point = y["event"]
        require(
            y["masks"][2] & (1 << point) and not y["masks"][0] & (1 << point),
            "not an opening point",
        )
        minimum = 1 / (65536 * n)
        remaining = new["to"] - t
        require(
            minimum / 4 <= remaining < minimum and t - new["from"] >= minimum / 4,
            "new proposal not explained by minimum",
        )
        return {
            "identical_trials": index,
            "original": old,
            "candidate": new,
            "original_minimum": minimum,
            "distance_to_end": remaining,
        }
    raise ValueError("no distinct trial")


def audit(work, comparison):
    checked(work)
    reference = read(HERE / "transfer.json")
    candidate = read(comparison)
    require(
        candidate["control_sha256"] == sha(HERE / "transfer.json")
        and candidate["minimum_divisor"] == 4,
        "wrong comparison",
    )
    data = {}
    for n in LEVELS:
        logs = []
        for directory, study in [
            (folder(work, n), reference),
            (location(work, n), candidate),
        ]:
            path = directory / "trace.jsonl"
            row = study["levels"][str(n)]
            require(sha(path) == row["trace_sha256"], "wrong trace")
            lines = path.read_bytes().splitlines()
            require(len(lines) == row["attempts"], "incomplete trace")
            logs.append(lines)
        data[str(n)] = first(*logs, n)
    return {"comparison_sha256": sha(comparison), "levels": data}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("comparison", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    save(args.out, audit(args.work.resolve(), args.comparison))
