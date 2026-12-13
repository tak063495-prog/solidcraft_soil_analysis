"""Audit completed post-closure cap trials independently, including the baseline prefix."""

import argparse
import json
from pathlib import Path

import numpy as np
from assess import GRID, audit_case, score
from boundary_audit import contrast, split_trials
from closed_step import PATHS, case, folder, identity
from fixed_transfer import audit_trace, same_prefix, stage_verdict
from route_report import replay
from uniform import HERE, LEVELS, original, read, require, save, sha

BASE = HERE / PATHS["original"][0]


def check_widths(old, new, counts, n):
    require(
        len(counts) == GRID
        and counts[0] == 0
        and counts[-1] == 32
        and np.all(np.diff(counts.astype(int)) >= 0),
        "unexpected closure sequence",
    )
    full = int(np.flatnonzero(counts == 32)[0]) + 1
    cap = 1 / (4 * n)
    # Every trial exposes the old mask. Only acceptance advances it.
    mask = (1 << 32) - 1
    sampled = []
    capped = []
    for row in new:
        if mask == 0:
            capped.append(row)
            require(0 < row["to"] - row["from"] <= cap + 1e-15, "step cap exceeded")
        if row["path"] is not None:
            a, _, _ = row["path"]["masks"]
            require(a == mask, "different committed open mask")
        if row["accepted"]:
            require(row["path"] is not None, "missing accepted mask")
            mask = row["path"]["masks"][2]
            if (row["to"] * GRID).is_integer():
                sampled.append(32 - mask.bit_count())
    require(np.array_equal(sampled, counts), "different contact counts")
    changed = next(
        (i for i, (a, b) in enumerate(zip(old, new)) if a != b), min(len(old), len(new))
    )
    require(
        changed == len(old) == len(new)
        or (
            changed < min(len(old), len(new))
            and new[changed]["from"] == old[changed]["from"]
            and new[changed]["from"] >= (full - 1) / GRID
            and new[changed] in capped
            and new[changed]["to"] < old[changed]["to"]
        ),
        "difference before closure or not a smaller step",
    )
    after = [row for row in new if row["from"] >= full / GRID]
    require(
        after and all(0 < r["to"] - r["from"] <= cap + 1e-15 for r in after),
        "step cap exceeded",
    )
    return {
        "full_grid": full,
        "all_capped_trials": len(capped),
        "first_changed_trial": None if changed == len(new) else changed + 1,
        "first_changed_from": None if changed == len(new) else new[changed]["from"],
        "cap": cap,
        "maximum_after_full": max(r["to"] - r["from"] for r in after),
        "attempts_after_full": len(after),
        "accepted_after_full": sum(row["accepted"] for row in after),
    }


def level(parent, work, n):
    reference = folder(parent, "original", n)
    target = work / f"closed-{n}"
    earlier = read(BASE)["levels"][str(n)]
    require(
        sha(target / "input.json")
        == earlier["input_sha256"]
        == sha(reference / "input.json"),
        "changed input",
    )
    item, h = audit_case(target, n, case("original", n), original("original", n))
    item["closing_audit"] = audit_trace(target, item["trace_sha256"])
    diff = contrast(reference, earlier, target, item, h)
    same_prefix(diff)
    before = replay(reference, earlier)
    count = min(3 * GRID, h.count)
    for field in h.meta["fields"]:
        require(
            np.array_equal(
                h.grid(field, GRID)[:count], before.grid(field, GRID)[:count]
            ),
            "changed earlier field",
        )
    if item["stages"][3]["last_accepted"] == 1.0:
        a, b = [
            list(map(json.loads, split_trials(place, report)["recontact"]))
            for place, report in ((reference, earlier), (target, item))
        ]
        status = h.grid("contact_status", GRID)[3 * GRID : 4 * GRID]
        item["changed_status_entries"] = int(
            np.count_nonzero(
                status != before.grid("contact_status", GRID)[3 * GRID : 4 * GRID]
            )
        )
        item["step_check"] = check_widths(a, b, (status != 0).sum(axis=1), n)
    return item, diff, h


def audit(parent, work, only=None):
    build = identity(parent, work)
    require(build == read(work / "build.json"), "unexpected driver")
    levels = {}
    diffs = {}
    histories = []
    for n in [only] if only else LEVELS:
        item, diff, h = level(parent, work, n)
        levels[str(n)], diffs[str(n)] = item, diff
        histories.append(h)
        print(n, item["attempts"], item["complete"], item.get("step_check"), flush=True)
    report = {
        "baseline_sha256": sha(BASE),
        "build": build,
        "levels": levels,
        "comparisons": diffs,
    }
    if only is None:
        report.update(score(histories))
        report["verdict"] = stage_verdict(report)
        print(report["verdict"])
    require(identity(parent, work) == build, "changed build")
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("parent", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--level", type=int, choices=LEVELS)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    result = audit(args.parent, args.work, args.level)
    if args.check:
        require(read(args.output) == result, "different saved results")
    else:
        save(args.output, result)
