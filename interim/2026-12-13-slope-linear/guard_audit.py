"""Audit the enlarged-partition Armijo decisions and common endpoints."""

import argparse
import json
import math
from pathlib import Path

import growth
import growth_audit
import guard
from compare import events, load, require
from experiment import replay
from parent_audit import untimed
from span_fields import POINTS, fields


def parse(rows):
    filtered = []
    probes = []
    pending = None
    for event in rows:
        if event["kind"] != "partition_probe":
            if pending is not None:
                require(
                    event["kind"] == "newton"
                    and event["newton_iteration"] == pending["iteration"] + 1,
                    "missing post-probe Newton iterate",
                )
                level = (
                    pending["proposed_max"]
                    if pending["adopt"]
                    else pending["previous_max"]
                )
                require(
                    event["maximum_material_partitions"] == level,
                    "partition rollback mismatch",
                )
                if pending["adopt"]:
                    require(
                        event["relative_force_residual"]
                        == filtered[2]["relative_force_residual"],
                        "missing constrained restart",
                    )
                pending = None
            filtered.append(event)
            continue
        require(
            len(filtered) >= 4
            and filtered[-1]["kind"] == "linear_solved"
            and filtered[-2]["kind"] == "newton",
            "probe outside line search",
        )
        current = filtered[-2]
        i = event["iteration"]
        require(
            current["newton_iteration"] == filtered[-1]["newton_iteration"] == i
            and event["progress"] == growth.END
            and 0 <= i < 35
            and current["relative_force_residual"] == event["old_relative"]
            and current["maximum_material_partitions"] == event["previous_max"]
            and 0 < event["previous_max"] <= event["proposed_max"] <= 50000
            and 0 < event["changed"] <= POINTS,
            "unexpected proposal",
        )
        alpha = event["alpha"]
        require(
            alpha in {2.0**-j for j in range(16)}
            and (
                pending is None
                or (
                    not pending["adopt"]
                    and pending["iteration"] == i
                    and alpha < pending["alpha"]
                )
            ),
            "nondecreasing or invalid search fraction",
        )
        base = event["base_norm"]
        next_norm = event["candidate_norm"]
        require(
            0 <= base < math.inf
            and 1 <= event["scale"] < math.inf
            and (next_norm is None or 0 <= next_norm < math.inf),
            "invalid merit value",
        )
        adopt = next_norm is not None and next_norm < base * (1.0 - 1e-4 * alpha)
        require(event["adopt"] is adopt, "wrong partition decision")
        pending = event
        probes.append(event)
    require(pending is None and probes, "missing partition probe")
    return filtered, probes


def summary(folder):
    old = growth.EVIDENCE / "x8"
    reference = growth_audit.summary(old, "x8")
    control = load(old / "summary.json")
    require(
        reference == {k: v for k, v in control.items() if k != "endpoint"},
        "control changed",
    )
    build = load(folder / "build.json")
    path = folder / "x8.jsonl"
    rows, probes = parse(events(path))
    trial = growth_audit.trace(
        build, "x8", rows, expected_files=guard.manifest, plan=guard.PLAN
    )
    source = reference["source"].copy()
    source["binary"] = build["binary"]
    require(
        source == trial["source"]
        and trial["outcome"]["control"] == reference["outcome"]["control"],
        "different origin or target",
    )
    before = events(old / "x8.jsonl")
    split = next(
        i
        for i, v in enumerate(rows)
        if v["kind"] == "linear_solved"
        and v["newton_iteration"] == probes[0]["iteration"]
    )
    require(
        untimed(before[1 : split + 1]) == untimed(rows[1 : split + 1]),
        "different pre-probe prefix",
    )
    trajectory = [r for r in rows if r["kind"] == "newton"]
    return {
        **trial,
        "trace_sha256": replay.sha(path),
        "build_sha256": replay.sha(folder / "build.json"),
        "original_trace_sha256": reference["trace_sha256"],
        "additional_evaluations": len(probes) * 2,
        "proposals": len(probes),
        "adopted": sum(v["adopt"] for v in probes),
        "peak_partitions": max(r["maximum_material_partitions"] for r in trajectory),
        "reset_iterations": [
            r["newton_iteration"]
            for r in trajectory[1:]
            if r["relative_force_residual"] == trajectory[0]["relative_force_residual"]
        ],
    }


def retain(work, out):
    guard.verify(work)
    report = summary(work)
    result = report["outcome"]
    folder = work / "data/x8"
    require(folder.exists() == result["matched"], "unmatched endpoint files")
    endpoint = fields(folder, result, end=growth.END) if result["matched"] else None
    out.mkdir(parents=True)
    for name in ("build.json", "x8.jsonl"):
        (out / name).write_bytes((work / name).read_bytes())
    require(report == summary(out), "trace changed")
    report["endpoint"] = endpoint
    (out / "summary.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    print(retain(args.work, args.out)["outcome"])
