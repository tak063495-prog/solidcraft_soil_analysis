"""Compare retained C-01 controls and slip-weight settings at six loading paths."""

import argparse
import json
import math
from pathlib import Path

from assess import CATEGORIES
from boundary_report import (
    CAP,
    GRID,
    HERE,
    LABELS,
    LEVELS,
    STAGE_NAMES,
    STAGES,
    extract,
    read,
    require,
    sha,
    stage_verdict,
)
from native_opening import PARTIAL
from opening_pair import compare
from route_report import HASHES, NAMES, PATHS

PAGE = HERE / "opening-matrix.html"
WEIGHTED = {
    "partial": "partial-12.json",
    "opening-75": "opening-75.json",
    "opening-80": "weighted-opening-80-report.json",
    "opening-90": "weighted-opening-90-report.json",
    "original": "weighted-step.json",
    "alternate": "weighted-alternate-report.json",
}
PAIRED = {
    "partial": ("partial-pair.json", PARTIAL),
    "opening-75": ("opening-pair-75.json", 0.75),
}


def checked_score(row):
    a, b = row["coarse_norm"], row["fine_norm"]
    p, c = row["observed_order"], row["cosine"]
    require(all(math.isfinite(x) and x >= 0 for x in (a, b)), "invalid norm")
    if min(a, b) > 0:
        require(
            math.isclose(p, math.log2(a / b), rel_tol=1e-13, abs_tol=1e-15)
            and abs(c) <= 1 + 1e-12,
            "invalid order or direction",
        )
        trend = "decreasing_aligned" if p > 0 and c > 0 else "withheld"
    else:
        require(p is None and c is None, "undefined order or direction")
        trend = "identical" if a == b else "undefined"
    require(trend == row["trend"], "wrong trend")


def verified(report):
    require(
        list(report["levels"]) == list(map(str, LEVELS))
        and stage_verdict(report) == report["verdict"],
        "wrong levels or stage counts",
    )
    result = extract(report)
    for field, rows in zip(LABELS, result["cells"], strict=True):
        if field not in CATEGORIES:
            for cell in rows:
                checked_score(cell)
    return result


def pair(key, name):
    right = HERE / WEIGHTED[key]
    b = read(right)
    if key in PAIRED:
        filename, target = PAIRED[key]
        left = HERE / filename
        combined = read(left)
        a = combined["control"]
        require(
            combined["weighted_sha256"] == sha(right)
            and combined["weighted_passed"] is b["passed"]
            and combined["comparison"] == compare(a, b)
            and a["opening"] == b["opening"] == target
            and a["cap"] == b["cap"] == CAP,
            "wrong native controls",
        )
        for n in map(str, LEVELS):
            row = combined["matches"][n]
            x, y = (report["levels"][n] for report in (a, b))
            require(
                row["common_prefix"] == 3 * GRID
                and row["extra_attempts"] == y["attempts"] - x["attempts"]
                and row["extra_accepted"] == y["accepted"] - x["accepted"]
                and all(
                    x["receipt"][k] == y["receipt"][k]
                    for k in ("driver_sha256", "parent_input_sha256", "level")
                ),
                "changed native pairing",
            )
            if key == "partial":
                require(
                    all(
                        v["contact"]["open"]["open_at_end"] == 12
                        and v["contact"]["recontact"]["first_all_closed"] == 21
                        for v in (x, y)
                    ),
                    "different partial opening",
                )
    else:
        left = HERE / PATHS[key][0]
        a = read(left)
        require(
            sha(left) == b["baseline_sha256"] == HASHES[key]
            and b.get("route", "original") == key
            and all(
                a["levels"][n]["input_sha256"] == b["levels"][n]["input_sha256"]
                for n in map(str, LEVELS)
            ),
            "changed study input",
        )
    control, weighted = verified(a), verified(b)
    require(
        all(
            x[:3] == y[:3]
            for x, y in zip(control["cells"], weighted["cells"], strict=True)
        ),
        "changed before recontact",
    )
    return {
        "id": key,
        "name": name,
        "reports": [{"name": file.name, "sha256": sha(file)} for file in (left, right)],
        "methods": [control, weighted],
    }


def data():
    names = ("部分開離", "75%", *NAMES)
    routes = [pair(k, name) for k, name in zip(WEIGHTED, names, strict=True)]
    for a, b in zip(routes[-2]["methods"], routes[-1]["methods"], strict=True):
        require(
            all(x[:4] == y[:4] for x, y in zip(a["cells"], b["cells"], strict=True)),
            "early divergence on alternate",
        )
    return {
        "routes": routes,
        "levels": LEVELS,
        "cap": CAP,
        "stages": STAGE_NAMES,
        "fields": LABELS,
        "categories": sorted(CATEGORIES),
    }


def render(info):
    template = PAGE.with_suffix(".template.html").read_text(encoding="utf8")
    require(template.count("@@DATA@@") == 1, "missing data placeholder")
    encoded = json.dumps(
        info, allow_nan=False, separators=(",", ":"), ensure_ascii=False
    )
    return template.replace("@@DATA@@", encoded.replace("<", "\\u003c")).encode("utf8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, default=PAGE)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = data()
    raw = render(result)
    if not args.check:
        with args.output.open("xb") as f:
            f.write(raw)
    require(args.output.read_bytes() == raw, "different report")
    print(len(result["routes"]) * 2 * len(LABELS) * (len(STAGES) + 1), "comparisons")
