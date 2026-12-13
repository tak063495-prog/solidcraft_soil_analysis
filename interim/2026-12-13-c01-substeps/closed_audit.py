"""Audit completed post-closure cap trials independently, including the baseline prefix."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from assess import GRID, audit_case, score
from boundary_audit import contrast, split_trials
from closed_step import PATHS, identity, study_files
from fixed_transfer import audit_trace, same_prefix, stage_verdict
from route_report import replay
from uniform import HERE, LEVELS, read, require, save, sha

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


def proposal(row, n, minimum):
    """Return baseline and weighted targets after a completed trial."""
    path = row["path"]
    end = row["to"]
    require(
        row["accepted"] and path and not path["rejected"] and 0 < end < 1,
        "not an accepted interior point",
    )
    boundary = (math.floor(end * n) + 1) / n
    if boundary <= end + 16 * math.ulp(1.0):
        boundary = min(1.0, boundary + 1 / n)
    remaining = boundary - end
    original = path["next"]
    require(0 < original <= 1 / n and remaining > 0, "missing proposal")
    new = original
    slip = 4 * (path["slip"] / path["slip_budget"])
    work = path["work"] / path["work_budget"]
    if path["masks"] == [0, 0, 0] and slip > work:
        width = row["to"] - row["from"]
        length = 0.9 * width / math.sqrt(slip)
        ratio = remaining / length
        pieces = max(1, math.floor(ratio) + (ratio - math.floor(ratio) >= 0.5))
        new = min(original, max(remaining / pieces, minimum))

    def target(width):
        x = min(end + width, boundary)
        return 1.0 if x >= 1 - 1e-12 else x

    return target(original), target(new)


def check_proposals(old, new, counts, n, minimum):
    require(
        len(counts) == GRID
        and counts[0] == 0
        and counts[-1] == 32
        and np.all(np.diff(counts.astype(int)) >= 0),
        "unexpected closure sequence",
    )
    full = int(np.flatnonzero(counts == 32)[0]) + 1
    mask = (1 << 32) - 1
    sampled = []
    shortened = []
    for i, row in enumerate(new):
        if row["path"] is not None:
            require(row["path"]["masks"][0] == mask, "different committed open mask")
        if not row["accepted"]:
            continue
        mask = row["path"]["masks"][2]
        if (row["to"] * GRID).is_integer():
            sampled.append(32 - mask.bit_count())
        if row["to"] == 1:
            require(i + 1 == len(new), "continued after stage end")
            continue
        before, after = proposal(row, n, minimum)
        require(
            i + 1 < len(new)
            and row["to"] == new[i + 1]["from"]
            and new[i + 1]["to"] == after <= before,
            "different post-acceptance proposal",
        )
        if after < before:
            shortened.append(i + 1)
    require(np.array_equal(sampled, counts), "different contact counts")
    first = shortened[0] if shortened else len(new)
    require(
        old[:first] == new[:first]
        and (
            (not shortened and new == old)
            or (
                shortened
                and first < len(old)
                and new[first]["from"] == old[first]["from"]
                and new[first]["to"] < old[first]["to"]
                and new[first]["from"] >= (full - 1) / GRID
            )
        ),
        "different original history before weighted step",
    )
    return {
        "full_grid": full,
        "shorter_proposals": len(shortened),
        "first_changed_trial": first + 1 if shortened else None,
        "first_changed_from": new[first]["from"] if shortened else None,
        "last_shortened_from": new[shortened[-1]]["from"] if shortened else None,
    }


def level(parent, work, n, *, weighted=False, route="original"):
    reference, target, config, pinned, earlier = study_files(
        parent, work, n, route, weighted=weighted
    )
    require(
        sha(target / "input.json")
        == earlier["input_sha256"]
        == sha(reference / "input.json"),
        "changed input",
    )
    item, h = audit_case(target, n, config, pinned)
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
        counts = (status != 0).sum(axis=1)
        if weighted:
            item["step_check"] = check_proposals(
                a, b, counts, n, config["settings"]["minimum_increment"]
            )
        else:
            item["step_check"] = check_widths(a, b, counts, n)
    return item, diff, h


def audit(parent, work, only=None, *, weighted=False, route="original"):
    build = identity(parent, work, weighted=weighted)
    require(build == read(work / "build.json"), "unexpected driver")
    levels = {}
    diffs = {}
    histories = []
    for n in [only] if only else LEVELS:
        item, diff, h = level(parent, work, n, weighted=weighted, route=route)
        levels[str(n)], diffs[str(n)] = item, diff
        histories.append(h)
        print(n, item["attempts"], item["complete"], item.get("step_check"), flush=True)
    report = {
        "baseline_sha256": sha(HERE / PATHS[route][0]),
        **({"route": route} if route != "original" else {}),
        "build": build,
        "levels": levels,
        "comparisons": diffs,
    }
    if only is None:
        report.update(score(histories))
        report["verdict"] = stage_verdict(report)
        print(report["verdict"])
    require(identity(parent, work, weighted=weighted) == build, "changed build")
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("parent", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--level", type=int, choices=LEVELS)
    p.add_argument("--weighted", action="store_true")
    p.add_argument("--route", choices=PATHS, default="original")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    result = audit(
        args.parent, args.work, args.level, weighted=args.weighted, route=args.route
    )
    if args.check:
        require(read(args.output) == result, "different saved results")
    else:
        save(args.output, result)
