"""Compare the 0.75 C-01 trials without changing the reference or any criterion."""

import argparse
import json

from closed_audit_pair import decision
from closed_loading import BASE_SHA, HERE, MODES, ORIGINAL, parent, read, require, sha
from closed_loading_audit import OUT, validate, verify_level
from closed_proposal import EXPECTED_MID, MID
from opening_matrix import CAP, LABELS, STAGE_NAMES
from work_origins import PAIRS

DOUBLED = HERE / "recontact-75.json"
DOUBLE_SHA = "bfe4d02c12bfc8c0cf4a833a15e23fcced4f63117761e5b1ea9fb1dae63e23d6"
PAGE = HERE / "closed-loading.html"
TEMPLATE = HERE / "closed-loading.template.html"
METRICS = ("reaction", "plastic_dissipation")
SCOPES = ("recontact", "common")
NAMES = {
    "baseline": "元の基準",
    "middle": "再接触の下限を変更",
    "doubled": "再接触の下限を倍増",
    "capped": "全点接触後に刻みを制限",
    "floor": "接触中の分割下限を統一",
    "weighted": "統一後に滑りを重視",
}


def retained():
    cap = parent()
    cases = {"baseline": read(ORIGINAL)}
    for mode, path, expected, key in (
        ("middle", MID, EXPECTED_MID, "recontact_75_mid"),
        ("doubled", DOUBLED, DOUBLE_SHA, "recontact_75"),
    ):
        source = read(path)
        require(
            sha(path) == expected and source["reference"] == BASE_SHA,
            "wrong recontact history",
        )
        cases[mode] = source[key]
    cases["capped"] = cap["capped"]
    return cases


def value(trial, metric, stage):
    row = trial["fields"][metric]
    return row["by_stage"][stage] if stage != "common" else row["common"]


def describe(mode, trial, base, *, label=None):
    for row in trial["levels"].values():
        verify_level(row)
    gate = decision(base, trial)
    attempts = [
        [r["attempts"] for r in rec["stages"]] for rec in trial["levels"].values()
    ]
    result = {
        "name": NAMES[mode] if label is None else label,
        "attempts": attempts,
        "max_attempts": max(map(max, attempts)),
        "total": sum(map(sum, attempts)),
        "complete": all(r["complete"] for r in trial["levels"].values()),
        "candidate": gate["candidate"],
        "smaller": gate["smaller"] if mode != "baseline" else None,
        "gaps": [],
    }
    if gate["comparison"] is None:
        return result
    rows = {}
    failures = []
    for key in LABELS:
        rows[key] = {}
        for stage in STAGE_NAMES:
            cell = value(trial, key, stage)
            if not cell["meets"]:
                failures.append([key, stage])
            rows[key][stage] = cell
    result.update(
        common=trial["meets_on_prefix"],
        passed=trial["verdict"]["passed"],
        failures=failures,
        metrics=rows,
    )
    require(
        len(failures)
        == len(LABELS) * len(STAGE_NAMES) - result["common"] - result["passed"],
        "inconsistent cell count",
    )
    for metric in METRICS:
        for scope in SCOPES:
            for pair in PAIRS:
                before = value(base, metric, scope)[pair + "_norm"]
                row = gate["comparison"][metric][scope][pair]
                require(
                    row["smaller"] == (row["norm"] < before),
                    "inconsistent strict reduction",
                )
                result["gaps"].append(
                    [
                        metric,
                        scope,
                        pair,
                        before,
                        row["norm"],
                        row["change"],
                        row["smaller"],
                    ]
                )
    return result


def catalog(report):
    cases = retained()
    if report is not None:
        validate(report)
        cases.update({key: report["cases"][key]["trial"] for key in MODES})
    return {
        "cap": CAP,
        "fields": LABELS,
        "stages": STAGE_NAMES,
        "cases": {k: describe(k, t, cases["baseline"]) for k, t in cases.items()},
    }


def render(data):
    raw = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    template = TEMPLATE.read_text(encoding="utf8")
    # Preserve the six-condition HTML and its published digest byte for byte.
    if "notes" in data:
        marker = "const notes={"
        require(
            template.count(marker) == 1
            and set(data["notes"]) == set(data["cases"]) - set(NAMES)
            and data["initial"] in data["notes"],
            "invalid extra cases",
        )
        template = template.replace(marker, marker + "...input.notes,").replace(
            " || (cases.floor?", " || input.initial || (cases.floor?"
        )
    require(template.count("@@DATA@@") == 1 and "<" not in raw, "invalid template data")
    return template.replace("@@DATA@@", raw).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = catalog(read(OUT))
    page = render(data)
    if args.check:
        require(PAGE.read_bytes() == page, "different offline comparison")
    else:
        with PAGE.open("xb") as file:
            file.write(page)
    for key, case in data["cases"].items():
        print(
            key, case.get("passed"), case["smaller"], case["candidate"], case["total"]
        )
