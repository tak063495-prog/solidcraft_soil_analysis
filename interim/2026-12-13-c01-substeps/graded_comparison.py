"""Apply the predeclared eight strict reductions to the five partial C-01 runs."""

import argparse
import hashlib
import json
import math
from pathlib import Path

from factor_view import STAGE_NAMES, TITLES, verified_runs
from matched_audit import SPLIT, changes
from matched_floor import inputs
from partial_factors import (
    CASES,
    GRID,
    HERE,
    LEVELS,
    METRICS,
    PAIRS,
    PARTIAL_SHA,
    STAGES,
    read,
    require,
    save,
    sha,
)
from partial_view import inspect

NEW = "partial_graded"
GRADED = HERE / "partial-graded.json"
RESULT = HERE / "graded-comparison.json"
PAGE = HERE / "graded-comparison.html"


def check_graded(base, study):
    trial = study[NEW]
    require(
        study["reference"] == PARTIAL_SHA
        and trial["opening"] == base["opening"]
        and study["changes"] == changes(base, trial, label=NEW),
        "different graded comparison",
    )
    for n in LEVELS:
        a, b = (v["levels"][str(n)] for v in (base, trial))
        config, solver = inputs(n, partial_graded=True)
        raw = (json.dumps(config, indent=2, allow_nan=False) + "\n").encode()
        receipt = b["receipt"]
        pair = study["comparison"][str(n)]
        require(
            receipt["level"] == n
            and receipt["input.json"] == hashlib.sha256(raw).hexdigest()
            and receipt["driver_sha256"] == solver == a["receipt"]["driver_sha256"],
            "different graded input or solver",
        )
        require(
            pair["common_prefix"] == GRID * SPLIT
            and pair["accepted"] == sum(s["accepted"] for s in a["stages"][:SPLIT])
            and b["stages"][:SPLIT] == a["stages"][:SPLIT]
            and pair["extra_attempts"] == b["attempts"] - a["attempts"]
            and pair["extra_accepted"] == b["accepted"] - a["accepted"],
            "different control history",
        )
    return trial


def change(a, b):
    require(0 < a < math.inf and 0 <= b < math.inf, "invalid reference or trial gap")
    return {"norm": b, "change": (b - a) / a, "smaller": b < a}


def gaps(base, trial):
    """Measure changes on one fixed path, independent of the pass/fail gates."""
    require(
        base["opening"] == trial["opening"]
        and base["common_coordinates"]
        == trial["common_coordinates"]
        == GRID * len(STAGES)
        and tuple(base["levels"]) == tuple(trial["levels"]) == tuple(map(str, LEVELS)),
        "different opening path or comparison grid",
    )
    comparisons = {}
    smaller = 0
    for metric in METRICS:
        before, after = (run["fields"][metric] for run in (base, trial))
        rows = {}
        for window in ("recontact", "common"):
            a, b = (
                f["common"] if window == "common" else f["by_stage"][window]
                for f in (before, after)
            )
            row = {"cosine": b["cosine"]}
            for pair in PAIRS:
                key = pair + "_norm"
                entry = change(a[key], b[key])
                smaller += int(entry["smaller"])
                if window == "common":
                    # A positive contribution increases the squared full-path gap.
                    parts = {}
                    for stage in STAGES:
                        x, y = (v["by_stage"][stage][key] for v in (before, after))
                        parts[stage] = (y - x) * (y + x) / a[key] ** 2
                    require(
                        math.isclose(
                            math.fsum(parts.values()),
                            (b[key] / a[key]) ** 2 - 1,
                            abs_tol=1e-12,
                            rel_tol=1e-12,
                        ),
                        "inconsistent stage norms",
                    )
                    entry["squared_contributions"] = parts
                row[pair] = entry
            rows[window] = row
        comparisons[metric] = rows
    return comparisons, smaller


def compare(base, trial):
    score = inspect(trial)
    levels = list(trial["levels"].values())
    require(all(r["within_cap"] for r in levels), "cap exceeded")
    comparisons, smaller = gaps(base, trial)
    return {
        **score,
        "accepted": sum(r["accepted"] for r in levels),
        "max_force_residual_ratio": max(
            r["reassembly"]["maxima"]["force_residual_ratio"] for r in levels
        ),
        "opened": [r["contact"]["open"]["open_at_end"] for r in levels],
        "first_closed": [r["contact"]["recontact"]["first_all_closed"] for r in levels],
        "comparisons": comparisons,
        "smaller": smaller,
        "candidate": score["success"] and smaller == 8,
    }


def evaluate():
    runs, _ = verified_runs()
    runs.append(check_graded(runs[0], read(GRADED)))
    return {
        "reference": PARTIAL_SHA,
        "graded_sha256": sha(GRADED),
        "cases": {
            key: compare(runs[0], report)
            for key, report in zip((*CASES, NEW), runs, strict=True)
        },
    }


def render(summary):
    template = PAGE.with_suffix(".template.html").read_text(encoding="utf8")
    require(template.count("@@DATA@@") == 1, "wrong graded template")
    data = {
        "cases": summary["cases"],
        "names": dict(
            zip((*CASES, NEW), (*TITLES, "開離 1.5 倍・再接触 2 倍"), strict=True)
        ),
        "stages": STAGE_NAMES,
    }
    raw = json.dumps(data, separators=(",", ":"), ensure_ascii=False, allow_nan=False)
    return template.replace("@@DATA@@", raw.replace("<", "\\u003c")).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, default=RESULT)
    cli.add_argument("--html", type=Path, default=PAGE)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    summary = evaluate()
    page = render(summary)
    if args.check:
        require(summary == read(args.output), "different graded comparison")
        require(page == args.html.read_bytes(), "different graded page")
    else:
        require(not args.html.exists(), "use a fresh HTML destination")
        save(args.output, summary)
        with args.html.open("xb") as out:
            out.write(page)
    for key, row in summary["cases"].items():
        print(key, row["smaller"], row["candidate"])
