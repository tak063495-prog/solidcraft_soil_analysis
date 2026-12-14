"""Check the four partial C-01 studies and render a portable Japanese comparison."""

import argparse
import json
from pathlib import Path

from matched_audit import changes
from opening_matrix import CAP, CATEGORIES, LABELS, STAGE_NAMES, verified
from partial_factors import (
    BOTH_SHA,
    CASES,
    GRID,
    HERE,
    LEVELS,
    METRICS,
    NAMES,
    PAIRS,
    PARTIAL_SHA,
    START,
    WINDOWS,
    combine,
    displayed,
    read,
    require,
    sha,
)
from partial_view import inspect

PAGE = HERE / "partial-factors.html"
TITLES = ("基準", "開離のみ", "再接触のみ", "両方")


def unpack(row, norms):
    numerators = list(map(int, row["numerators"]))
    base, opening, closing, both, x, y, z, zz, overlap, mixed = numerators
    require(
        min(base, opening, closing, both, zz) >= 0
        and both - base == x + y + z
        and both - opening - closing + base == overlap + mixed
        and z * z <= 2 * zz * (base + both),
        "wrong signed effects",
    )
    entry = 1 << row["denominator_power"], numerators
    require(displayed(entry, norms) == row, "wrong displayed effect")
    return entry


def verify_effects(effects, runs):
    result = {}
    for key in METRICS:
        result[key] = {}
        for pair in PAIRS:
            values = []
            for stage in WINDOWS:

                def field(run, stage=stage, key=key, pair=pair):
                    row = run["fields"][key]
                    data = (
                        row["common"] if stage == "common" else row["by_stage"][stage]
                    )
                    return data[pair + "_norm"]

                item = effects[key][stage][pair]
                entry = unpack(item, [field(run) for run in runs])
                if stage == "common":
                    require(combine(values) == entry, "stage effects do not add up")
                values.append(entry)
                result[key].setdefault(stage, {})[pair] = item["values"]
    return result


def verified_runs():
    ref = HERE / "partial-12.json"
    both = HERE / "partial-double.json"
    report = read(HERE / "partial-factors.json")
    require(
        report["reference"] == sha(ref) == PARTIAL_SHA
        and report["combined"] == sha(both) == BOTH_SHA
        and report["order"] == list(CASES)
        and report["terms"] == list(NAMES),
        "changed references",
    )
    require("effects" in report, "incomplete comparison")
    base = read(ref)
    runs = [base]
    for name in CASES[1:]:
        comparison = read(both) if name == CASES[-1] else report["single"][name]
        trial = comparison[name]
        require(
            comparison["reference"] == PARTIAL_SHA
            and comparison["changes"] == changes(base, trial, label=name)
            and trial["opening"] == base["opening"],
            "wrong comparison",
        )
        for n in map(str, LEVELS):
            pair = comparison["comparison"][n]
            a, b = (v["levels"][n] for v in (base, trial))
            require(
                a["receipt"]["driver_sha256"] == b["receipt"]["driver_sha256"]
                and pair["extra_attempts"] == b["attempts"] - a["attempts"]
                and pair["common_prefix"]
                == GRID * (START if name == "partial_recontact" else START - 1)
                and report["shared_opening"][n]["common_prefix"] == GRID * START,
                "wrong pairing",
            )
        runs.append(trial)
    return runs, verify_effects(report["effects"], runs)


def payload():
    runs, effects = verified_runs()
    studies = []
    for key, title, run in zip(CASES, TITLES, runs, strict=True):
        check = verified(run)
        studies.append(
            {
                "id": key,
                "title": title,
                "score": inspect(run),
                "cells": check["cells"],
                "trials": check["trials"],
            }
        )
    return {
        "fields": LABELS,
        "windows": STAGE_NAMES,
        "categories": sorted(CATEGORIES),
        "cap": CAP,
        "studies": studies,
        "effects": effects,
    }


def render(data):
    template = PAGE.with_suffix(".template.html").read_text(encoding="utf8")
    require(template.count("@@DATA@@") == 1, "wrong template")
    body = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    return template.replace("@@DATA@@", body.replace("<", "\\u003c")).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, default=PAGE)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    raw = render(payload())
    if args.check:
        require(args.output.read_bytes() == raw, "changed factor viewer")
    else:
        with args.output.open("xb") as out:
            out.write(raw)
