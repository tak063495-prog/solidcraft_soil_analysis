"""Report the original fixed-count update with one new Newton initial guess."""

import argparse
import json
from collections import Counter
from pathlib import Path

from batch import ORDER, PC, STRESS, check, require, run, save, scaled, sha
from study import load, peak, relative
from tangents import WIDTHS, assess, perturbed, receive


def seeds(calls, previous, updated, primal):
    successful = []
    errors = {}
    unchanged = 0
    for i, ((item, reason), row, direct) in enumerate(
        zip(calls, updated, primal, strict=True)
    ):
        require(
            {k: v for k, v in row.items() if k not in (ORDER, "index")} == direct,
            "primal mismatch",
        )
        if reason is None:
            require(row == previous[1][i], "changed successful input")
            unchanged += 1
        elif row["error"]:
            errors[item["id"]] = row["error"]
        else:
            require(row["update"]["substeps"] == item["count"], "changed partition")
            successful.append(i)
    by_field = {}
    for field, key in (("stress", STRESS), ("pc", PC), ("tangent", ORDER)):
        by_field[field] = peak(
            {i: relative(updated[i], previous[64][i], key) for i in successful}, calls
        )
    return successful, {
        "unchanged": unchanged,
        "errors": errors,
        "recovered_by_point": dict(
            Counter(str(calls[i][0]["point"]) for i in successful)
        ),
        "maximum_relative_to_64": by_field,
    }


def inspect(folder, work, build=None):
    calls, previous, _ = load(folder)
    original = scaled(calls, 1)
    output = work / "endpoints.jsonl"
    probe = None
    if build:
        from build import EXE

        probe = build / ("partition_probe" + EXE)
        base = build / ("baseline" + EXE)
        work.mkdir(parents=True)
        snapshot = {
            "probe": sha(probe),
            "baseline": sha(base),
            "midpoint": sha(build / "crate/src/mcc_midpoint.rs"),
        }
        raw, _ = run(base, original)
        with output.open("xb") as f:
            f.write(raw)
        save(work / "build.json", snapshot)
    snapshot = json.loads((work / "build.json").read_bytes())
    rows = check(original, output.read_bytes())
    direct, primary = receive(work / "primal.jsonl", original, "--primal", probe)
    selected, summary = seeds(calls, previous, rows, direct)
    print(
        "unchanged",
        summary["unchanged"],
        "recovered",
        len(selected),
        "still stopped",
        len(summary["errors"]),
        flush=True,
    )
    checks = []
    if selected:
        for h in WIDTHS:
            cases = list(perturbed([original[i] for i in selected], h))
            ends, digests = receive(work / f"fd-{h}.jsonl", cases, "--primal", probe)
            report = assess(calls, selected, rows, cases, ends, h)
            checks.append(dict(report, digests=digests))
            print(
                h,
                report["evaluated"],
                report["both"],
                len(report["failed"]),
                flush=True,
            )
    if build:
        require(
            sha(probe) == snapshot["probe"] and sha(base) == snapshot["baseline"],
            "binary changed",
        )
    return {
        "manifest_sha256": sha(folder / "manifest.json"),
        "build": snapshot,
        "endpoint_sha256": sha(output),
        "primary": primary,
        **summary,
        "differences": checks,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--build", type=Path, help="omit to analyze the saved rows")
    a = p.parse_args()
    save(a.output, inspect(a.folder, a.work, a.build.resolve() if a.build else None))
