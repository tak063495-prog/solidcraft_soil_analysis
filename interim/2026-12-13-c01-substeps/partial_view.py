"""Package a self-contained C-01 partial-opening comparison from audited data."""

import argparse
import json
import math
from pathlib import Path

from opening_matrix import CAP, LABELS, STAGE_NAMES, STAGES, verified
from partial_origins import (
    CONTROL_SHA,
    FIELD,
    GRID,
    HERE,
    LEVELS,
    OPEN,
    PAIRS,
    PARTIAL_SHA,
    PHASES,
    POINTS,
    read,
    require,
    sha,
)

PAGE = HERE / "partial-view.html"


def close(a, b):
    require(math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-26), "wrong work contribution")


def inspect(report):
    summary = verified(report)
    require(report["cap"] == CAP and report["all_endpoints_partial"], "wrong benchmark")
    issues = [
        STAGE_NAMES[stage] + "・" + label
        for label, row in zip(LABELS.values(), summary["cells"], strict=True)
        for stage, score in zip((*STAGES, "common"), row, strict=True)
        if not score["pass"]
    ]
    require(
        report["passed"] is report["verdict"]["all_passed"]
        and report["passed"] is (not issues),
        "inconsistent decision",
    )
    return {
        "issues": issues,
        "common": summary["common"],
        "passed": summary["passed"],
        "attempts": sum(rows[-1][0] for rows in summary["trials"]),
        "peak": max(row[0] for rows in summary["trials"] for row in rows[:-1]),
        "success": report["passed"],
    }


def compare(trace, original, changed):
    reports = [original, changed]
    require(
        trace["grid"] == GRID
        and trace["stages"] == list(PHASES)
        and trace["levels"] == list(LEVELS)
        and trace["weighted_sha256"] == PARTIAL_SHA
        and len(set(trace["opened"])) == len(trace["opened"])
        and all(0 <= i < POINTS for i in trace["opened"]),
        "wrong origin trace",
    )
    for j, report in enumerate(reports):
        for i, n in enumerate(LEVELS):
            row = report["levels"][str(n)]
            bins = trace["accepted"][str(n)]
            require(
                row["receipt"]["input.json"] == trace["input_sha256"][j][i]
                and len(bins) == 2 * GRID
                and len(trace["opened"]) == row["contact"]["open"]["open_at_end"]
                and trace["first_closed"][j][i]
                == row["contact"]["recontact"]["first_all_closed"],
                "wrong origin input",
            )
            for k in (0, 1):
                for a, b, changed_coordinates in bins[k * GRID : (k + 1) * GRID]:
                    require(
                        type(a) is int
                        and type(b) is int
                        and min(a, b) >= n // GRID
                        and type(changed_coordinates) is bool
                        and (a == b or changed_coordinates),
                        "wrong accepted coordinates",
                    )
                require(
                    sum(r[j] for r in bins[k * GRID : (k + 1) * GRID])
                    == row["stages"][OPEN + k]["accepted"],
                    "wrong substeps",
                )
    for pair in PAIRS:
        part = trace["pairs"][pair]
        target = part["stages"][1]["change"]
        details = part["recontact"]
        rows = details["intervals"]
        require(
            len(rows) == 2 * GRID and len(details["point_terms"]) == POINTS,
            "missing samples",
        )
        for i in (2, 3):
            close(math.fsum(r[i] for r in rows), target)
        for group in (details["point_terms"], [r[4:] for r in rows]):
            for actual, total in zip(
                zip(*group, strict=True), details["terms"], strict=True
            ):
                close(math.fsum(actual), total)
        close(math.fsum(details["terms"]), target)
        for row in rows:
            close(row[0] + row[1], row[2])
            close(math.fsum(row[4:]), row[2])
        for i, source in enumerate(part["stages"][1]["sources"]):
            close(math.fsum(row[2] for row in rows[i * GRID : (i + 1) * GRID]), source)
        require(all(r[3] == 0 for r in rows[:GRID]), "observed a pre-recontact sample")
        for key, stage in (("largest_origin", 2), ("largest_observation", 3)):
            idx = details[key]
            peak = max(abs(r[stage]) for r in rows)
            require(
                (idx is None and not peak)
                or (
                    idx and 1 <= idx <= len(rows) and abs(rows[idx - 1][stage]) == peak
                ),
                "wrong peak",
            )
        for i, (key, row) in enumerate(zip(PHASES, part["stages"], strict=True)):
            close(math.fsum(row["sources"]), row["change"])
            close(row["after"] ** 2 - row["before"] ** 2, row["change"])
            row["reaction_kn"] = []
            for label, report in zip(("before", "after"), reports, strict=True):
                close(
                    row[label], report["fields"][FIELD]["by_stage"][key][pair + "_norm"]
                )
                row["reaction_kn"].append(
                    report["fields"]["reaction"]["by_stage"][key][pair + "_norm"]
                )
            require(len(row["sources"]) == i + 1, "wrong origins")
        part["total"] = [
            [r["fields"][name]["common"][pair + "_norm"] for r in reports]
            for name in ("reaction", FIELD)
        ]
        a, b = part["total"][1]
        close(math.fsum(s["change"] for s in part["stages"]), b * b - a * a)
    trace["scores"] = [inspect(r) for r in reports]
    return trace


def payload(*, double=True):
    control = HERE / "partial-pair.json"
    baseline = HERE / "partial-12.json"
    require(
        sha(control) == CONTROL_SHA and sha(baseline) == PARTIAL_SHA,
        "changed reference",
    )
    a, b = read(control)["control"], read(baseline)
    data = [compare(read(HERE / "partial-origins.json"), a, b)]
    require(data[0]["comparison"] == "weight_closed_slip", "wrong weight pair")
    if double:
        report = read(HERE / "partial-double.json")
        require(report["reference"] == PARTIAL_SHA, "different weighted reference")
        data.append(
            compare(
                read(HERE / "partial-double-origins.json"), b, report["partial_double"]
            )
        )
        require(data[-1]["comparison"] == "partial_double", "wrong double pair")
    return data


def render(data):
    template = PAGE.with_suffix(".template.html").read_text(encoding="utf8")
    require(template.count("@@DATA@@") == 1, "wrong template")
    raw = json.dumps(data, allow_nan=False, separators=(",", ":"))
    return template.replace("@@DATA@@", raw.replace("<", "\\u003c")).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--weights-only", action="store_true")
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--output", type=Path, default=PAGE)
    args = cli.parse_args()
    body = render(payload(double=not args.weights_only))
    if args.check:
        require(args.output.read_bytes() == body, "changed viewer")
    else:
        with args.output.open("xb") as out:
            out.write(body)
