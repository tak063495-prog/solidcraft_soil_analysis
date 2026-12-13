"""Check Aitken factors, accepted force reductions and the original h7 limits."""

import argparse
import json
import math
from pathlib import Path

import aitken
from compare import check, events, load, require
from experiment import HERE, replay
from parent_audit import untimed

EVIDENCE = HERE / "aitken-evidence"


def close(a, b):
    return math.isclose(a, b, rel_tol=2e-12, abs_tol=0)


def sift(rows):
    regular = []
    review = []
    previous = None
    for i, row in enumerate(rows):
        if row["kind"] != "aitken":
            regular.append(row)
            continue
        require(
            0 < i < len(rows) - 1
            and rows[i - 1]["kind"] == "linear_solved"
            and rows[i - 2]["kind"] == "newton"
            and rows[i + 1]["kind"] == "newton",
            "misplaced proposal",
        )
        before, after = rows[i - 2], rows[i + 1]
        j = row["iteration"]
        require(
            j == before["newton_iteration"] == rows[i - 1]["newton_iteration"]
            and j + 1 == after["newton_iteration"]
            and 1 <= j < 35,
            "wrong proposal index",
        )
        p, q, delta, product, alignment, weight, factor, scale, base = [
            row[k]
            for k in (
                "p",
                "q",
                "delta2",
                "product",
                "alignment",
                "previous_weight",
                "factor",
                "scale",
                "base_norm",
            )
        ]
        require(
            all(
                math.isfinite(v)
                for v in [p, q, delta, product, alignment, weight, factor, scale, base]
            )
            and p > 0
            and p * 0.5 <= q < 0.995 * p
            and 0.95 <= alignment <= 1 + 2e-12
            and delta > 0
            and scale >= 1
            and close(base / scale, before["relative_force_residual"]),
            "proposal eligibility",
        )
        require(
            close(p * p + product, alignment * p * q)
            and close(p * p + 2 * product + delta, q * q),
            "inconsistent correction geometry",
        )
        last = previous and previous["iteration"] + 1 == j and previous["adopt"]
        require(
            weight == (previous["factor"] if last else 1.0)
            and 1.0 < factor <= 8
            and close(factor, min(8.0, -weight * product / delta)),
            "wrong relaxation",
        )
        merit = row["candidate_norm"]
        require(
            type(row["allowed"]) is bool
            and (merit is None or (row["allowed"] and 0 <= merit < math.inf)),
            "invalid merit",
        )
        adopt = merit is not None and merit < base * (1.0 - 1e-4 * factor)
        require(adopt is row["adopt"], "changed adoption")
        if adopt:
            require(
                close(merit / scale, after["relative_force_residual"])
                and before["maximum_material_partitions"]
                == after["maximum_material_partitions"],
                "relaxed correction not reflected in next iterate",
            )
        previous = row
        review.append(row)
    return regular, review


def summary(path):
    build = load(path / "build.json")
    require(
        build["files"] == aitken.manifest() and build["pins"] == aitken.PINS,
        "wrong sources",
    )
    data = path / "h7.jsonl"
    control = events(aitken.BEFORE)
    original = check(control, "ilu0", control[0]["binary"], baseline=control)
    rows, review = sift(events(data))
    candidate = check(rows, "ilu0", build["binary"], baseline=control)
    first = next((v["iteration"] for v in review if v["adopt"]), None)
    end = len(rows) - 2 if first is None else 4 + 2 * first
    require(untimed(control[1:end]) == untimed(rows[1:end]), "changed Newton prefix")
    return {
        "trace_sha256": replay.sha(data),
        "build_sha256": replay.sha(path / "build.json"),
        "baseline_sha256": replay.sha(aitken.BEFORE),
        "original": original,
        "trial": candidate,
        "proposals": len(review),
        "adoptions": sum(v["adopt"] for v in review),
        "first_adoption": first,
        "evaluated": sum(v["allowed"] for v in review),
        "maximum_partitions": max(
            v["maximum_material_partitions"] for v in rows if v["kind"] == "newton"
        ),
    }


def retain(work, origin, out):
    aitken.verify(work, origin)
    report = summary(work)
    out.mkdir(parents=True)
    for name in ("build.json", "h7.jsonl"):
        (out / name).write_bytes((work / name).read_bytes())
    require(summary(out) == report, "trace changed")
    (out / "summary.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("origin", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    print(retain(args.work, args.origin, args.out))
