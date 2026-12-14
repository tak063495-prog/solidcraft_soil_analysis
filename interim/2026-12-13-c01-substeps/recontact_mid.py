"""Recheck all eight full-opening gaps, contact masks and signed point histories."""

import argparse
from pathlib import Path

from dissipation_origin import GRID, NAME
from recontact_carry import ORIGINAL, compare, signed_terms
from recontact_points import CARRY, HERE, check_terms, locate, read, require, save, sha
from recontact_windows import OUT as PREVIOUS
from recontact_windows import gaps, score, study

OUT = HERE / "recontact-mid-diagnosis.json"
SOURCE = HERE / "recontact-75-mid.json"


def validate(data):
    """Anchor both recomputations to the full-opening control and its fixed sample masks."""
    old = read(PREVIOUS)["full"]
    original = read(CARRY)
    carry, w = data["carry"], data["windows"]
    require(
        w["original_sha256"]
        == old["original_sha256"]
        == carry["baseline_sha256"]
        == original["baseline_sha256"]
        and w["trial_source_sha256"] == carry["trial_sha256"] == sha(SOURCE)
        and carry["baseline"] == original["baseline"]
        and w["baseline"] == old["baseline"]
        and w["opening"] == old["opening"],
        "wrong opening comparison",
    )
    for key in ("samples", "open_points"):
        require(w["contact"][key] == old["contact"][key], "changed mask")
    require(
        w["contact"]["different_from_reference"][0]
        == old["contact"]["different_from_reference"][0],
        "different baseline classifications",
    )
    report = read(SOURCE)["recontact_75_mid"]
    require(
        w["trial"] == score(report)
        and (w["comparison"], w["smaller"]) == gaps(read(ORIGINAL), report),
        "different reductions",
    )
    for stage, entry in carry["trial"]["stages"].items():
        require(
            report["fields"][NAME]["by_stage"][stage]
            == {"points": GRID, **entry["cumulative"]},
            "different cumulative metric",
        )
        if stage != "recontact":
            require(signed_terms(entry) == entry["terms"], "different mixed products")
    check_terms(data["points"], carry["trial"])
    require(
        w["candidate"] is (w["trial"]["passed"] and w["smaller"] == 8),
        "different verdict",
    )


def measure(base, changed):
    windows = study(base, changed, False, mid=True)
    carry = compare(base, changed, mid=True)
    points = locate(changed, read(SOURCE)["recontact_75_mid"], carry["trial"])
    data = {"windows": windows, "carry": carry, "points": points}
    validate(data)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("changed", type=Path)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = measure(args.base, args.changed)
    if args.check:
        require(read(args.output) == result, "different diagnosis")
    else:
        save(args.output, result)
    row = result["windows"]
    print(row["trial"], row["smaller"], row["candidate"])
