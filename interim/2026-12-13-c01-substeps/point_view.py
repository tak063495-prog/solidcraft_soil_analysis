"""Make an offline C-01 contact-by-contact view from audited signed work products."""

import argparse
import json
import math
from pathlib import Path

from recontact_mid import OUT as MIDDLE
from recontact_mid import validate
from recontact_points import CARRY, HERE, OUT, TERMS, check_terms, read, require, sha
from recontact_windows import OUT as WINDOWS

PAGE = HERE / "recontact-points.html"
TEMPLATE = HERE / "recontact-points.template.html"


def block(floors, points, carry, stats):
    check_terms(points, carry)
    denom = 1 << points["denominator_power_of_two"]
    stages = {}
    for name, group in points["stages"].items():
        row = carry["stages"][name]
        met = row["cumulative"]
        dot = int(row["dot_numerator"]) / denom
        product = met["coarse_norm"] * met["fine_norm"]
        require(
            product > 0
            and math.isclose(
                dot / product, met["cosine"], rel_tol=1e-11, abs_tol=1e-13
            ),
            "different direction",
        )
        values = {
            key: [int(x) * 10**12 / denom for x in group[key]]
            for key in (*TERMS, "total")
        }
        stages[name] = {
            **values,
            "negative": group["negative_samples"],
            "cosine": met["cosine"],
            "meets": met["meets"],
        }
    return {
        "floors": floors,
        "stages": stages,
        "passes": stats["by_stage"],
        "common": stats["common"],
    }


def series(mid=False):
    a = read(OUT)
    b = read(CARRY)
    w = read(WINDOWS)["full"]
    require(
        a["carry_sha256"] == sha(CARRY)
        and w["original_sha256"] == b["baseline_sha256"]
        and w["trial_source_sha256"] == b["trial_sha256"],
        "different sources",
    )
    rows = [block([12, 24, 48], a["baseline"], b["baseline"], w["baseline"])]
    if mid:
        m = read(MIDDLE)
        validate(m)
        rows.append(
            block([16, 32, 64], m["points"], m["carry"]["trial"], m["windows"]["trial"])
        )
    rows.append(block([24, 48, 96], a["doubled"], b["trial"], w["trial"]))
    return rows


def build(mid=False):
    template = TEMPLATE.read_text(encoding="utf-8")
    require(template.count("@@VALUES@@") == 1, "wrong template")
    content = json.dumps(series(mid), separators=(",", ":"), allow_nan=False)
    return template.replace("@@VALUES@@", content.replace("<", "\\u003c")).encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mid", action="store_true")
    parser.add_argument("--output", type=Path, default=PAGE)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    body = build(args.mid)
    if args.check:
        require(args.output.read_bytes() == body, "different contact page")
    else:
        with args.output.open("xb") as f:
            f.write(body)
