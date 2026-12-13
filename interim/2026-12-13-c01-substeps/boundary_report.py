"""Build a standalone field-by-stage comparison for the 80% opening experiment."""

import argparse
import json
import math
from pathlib import Path

from assess import CATEGORIES, GRID, STAGES
from boundary_reaction import CANDIDATE, CONTROL, TRIAL
from fixed_reclosure import CLOSING, FIXED, check_reuse
from loading_work import KEYS, LOADING
from mid_reclosure import MID
from paired_floor import PAIRED
from recontact_analysis import FLOOR
from reload_pair_audit import stage_verdict
from uniform import CAP, HERE, LEVELS, read, require, sha

CONDITIONS = (
    (CONTROL, "A　元の刻み", "各工程で同じ最小刻み"),
    (TRIAL, "B　全工程で 1/4", "全工程で最小刻みを縮小"),
    (CANDIDATE, "C　開離だけ 1/4", "初期体積を使用、再載荷を細分"),
    (FLOOR, "D　再接触を細分", "C に加え再接触の分割下限を倍増"),
    (PAIRED, "E　開離も細分", "D に加え開離の分割下限を倍増"),
    (LOADING, "F　せん断も細分", "E に加え最初のせん断の分割下限を倍増"),
    (CLOSING, "G　再接触を再細分", "D の再接触だけ N/16 から N/8 に変更"),
    (FIXED, "H　再接触を 32 に固定", "G・D・C の各 1 水準を再集計"),
    (MID, "I　再接触を中間の値に", "C と D の分割下限の平均 3N/64 を採用"),
)
BASELINES = {
    FLOOR: CANDIDATE,
    PAIRED: FLOOR,
    LOADING: PAIRED,
    CLOSING: FLOOR,
    FIXED: FLOOR,
    MID: FLOOR,
}
SOURCE = tuple(file for file, _, _ in CONDITIONS)
TEMPLATE = HERE / "boundary-report.template.html"
PAGE = HERE / "boundary-report.html"

LABELS = {
    "u": "節点変位",
    "stress": "有効応力",
    "strain": "ひずみ",
    "void": "間隙比",
    "pore": "間隙水圧",
    "plastic_strain": "塑性ひずみ",
    "jump": "相対変位",
    "traction": "接触力密度",
    "plastic_slip": "塑性滑り",
    "accumulated": "累積塑性滑り",
    "elastic_energy": "弾性エネルギー",
    "plastic_dissipation": "累積塑性散逸",
    "numerical_dissipation": "数値散逸",
    "endpoint_work": "終点仕事",
    "physical_pressure": "接触面の水圧",
    "water_load": "水荷重",
    "reaction": "反力",
    "gap": "開口量",
    "equivalent_plastic_strain": "相当塑性ひずみ",
    "plastic_work": "塑性仕事",
    "contact_status": "接触状態",
    "material_return": "材料の戻り先",
}
STAGE_NAMES = {
    "geostatic": "初期釣合い",
    "shear": "せん断",
    "open": "開離",
    "recontact": "再接触",
    "reverse": "反転",
    "reload": "再載荷",
    "return": "復帰",
    "common": "全工程",
}


def metric(field, row):
    if field in CATEGORIES:
        counts = row["mismatches"]
        require(
            len(counts) == 2 and all(type(n) is int and n >= 0 for n in counts),
            "invalid counts",
        )
        passed = counts == [0, 0]
        details = {"mismatches": counts}
    else:
        passed = row["trend"] in ("identical", "decreasing_aligned")
        details = {
            k: row[k]
            for k in ("trend", "coarse_norm", "fine_norm", "cosine", "observed_order")
        }
    require(passed is row["meets"], "different verdict")
    return {"pass": passed, **details}


def attempts(level):
    rows = level["stages"]
    require(
        level["complete"] and [r["stage"] for r in rows] == list(STAGES),
        "wrong trial stages",
    )
    counts = []
    for r in rows:
        tried, accepted = r["attempts"], r["accepted"]
        rejected = sum(r["rejections"].values())
        require(
            all(type(v) is int for v in (tried, accepted, *r["rejections"].values()))
            and all(v >= 0 for v in r["rejections"].values())
            and 0 < accepted <= tried <= CAP
            and accepted + rejected == tried
            and r["last_accepted"] == 1.0,
            "inconsistent trials",
        )
        counts.append([tried, rejected])
    totals = [sum(col) for col in zip(*counts, strict=True)]
    require(
        totals == [level["attempts"], level["attempts"] - level["accepted"]],
        "inconsistent totals",
    )
    return counts + [totals]


def extract(report):
    verdict = stage_verdict(report)
    require(
        verdict["complete"]
        and report["common_coordinates"] == GRID * len(STAGES)
        and set(report["fields"]) == set(LABELS),
        "incomplete comparison",
    )
    data = []
    for field in LABELS:
        scores = report["fields"][field]
        rows = [metric(field, scores["by_stage"][s]) for s in STAGES]
        rows.append(metric(field, scores["common"]))
        data.append(rows)
    require(
        sum(row[-1]["pass"] for row in data) == report["meets_on_prefix"], "wrong total"
    )
    return {
        "passed": verdict["passed"],
        "common": report["meets_on_prefix"],
        "cells": data,
        "trials": [attempts(report["levels"][str(n)]) for n in LEVELS],
    }


def work_details(data, reports):
    details = {}
    for name, file in (("paired", PAIRED), ("loading", LOADING)):
        require(data[name + "_sha256"] == sha(file), "unmatched work study")
        index = SOURCE.index(file)
        scores = reports[index]["fields"]
        for key in KEYS:
            src = data[name + "_split"][key]
            target = scores[key]["by_stage"]["open"]
            unit = 1 << src["denominator_power_of_two"]
            line = details.setdefault(str(list(LABELS).index(key)), [])
            for step in ("coarse", "fine"):
                r = src[step]
                a, b, dot, total = [
                    int(r[k])
                    for k in (
                        "entry_squared",
                        "increment_squared",
                        "entry_increment_dot",
                        "whole_squared",
                    )
                ]
                require(
                    a >= 0 and b >= 0 and dot**2 <= a * b and total == a + 2 * dot + b,
                    "inconsistent shear work",
                )
                values = [math.sqrt(k / unit) for k in (a, b, total)]
                angle = dot / math.sqrt(a * b) if a and b else None
                require(
                    values == [r[k + "_norm"] for k in ("entry", "increment", "whole")]
                    and angle == r["cosine"]
                    and math.isclose(values[-1], target[step + "_norm"], rel_tol=1e-12),
                    "inconsistent work norms",
                )
                line.append([index, step, *values, angle])
    return details


def reclosure_details(raw, pair, comparison):
    require(
        pair["before_sha256"] == sha(CANDIDATE) and pair["after_sha256"] == sha(FLOOR),
        "different reclosure pair",
    )
    records = [(CANDIDATE, pair, "before"), (FLOOR, pair, "after")]
    for key, source in (("G", CLOSING), ("H", FIXED), ("I", MID)):
        row = comparison[key]
        require(
            row["baseline_sha256"] == sha(FLOOR)
            and row["source_sha256"] == sha(source),
            "different reclosure source",
        )
        records.append((source, row["reaction"], "after"))
    result = []
    for file, record, target in records:
        require(
            record["split"]
            == {"first": 231, "full": 235, "contact_counts": [10, 19, 23, 31, 32]},
            "different contact transition",
        )
        index = SOURCE.index(file)
        scores = raw[index]["fields"]["reaction"]["by_stage"]["recontact"]
        require(record["metrics"][target] == scores, "different force metric")
        integers = [
            int(record["integer_numerators"][k][target])
            for k in ("open", "closing", "closed", "all")
        ]
        require(sum(integers[:3]) == integers[3], "phase contributions inconsistent")
        unit = 1 << record["denominator_power_of_two"]
        values = [v * 10**12 / unit for v in integers]
        require(
            math.isclose(
                (scores["coarse_norm"] ** 2 - scores["fine_norm"] ** 2) * 1e12,
                values[-1],
                rel_tol=1e-9,
                abs_tol=1e-11,
            ),
            "inconsistent force norm",
        )
        result.append([index, *values])
    return result


def payload():
    require(
        tuple(STAGE_NAMES) == (*STAGES, "common") and LEVELS == (256, 512, 1024),
        "different case",
    )
    raw = [read(file) for file in SOURCE]
    require(
        raw[1]["control_sha256"] == sha(CONTROL)
        and raw[1]["minimum_divisor"] == 4
        and raw[0]["opening_factor"] == 0.8
        and raw[2]["prior_verdicts"] == [stage_verdict(x) for x in raw[:2]]
        and raw[2]["verdict"] == stage_verdict(raw[2])
        and all(
            r["baseline_sha256"] == sha(BASELINES[SOURCE[i]])
            and r["driver_sha256"] == raw[2]["control"]["driver_sha256"]
            and r["verdict"] == stage_verdict(r)
            for i, r in enumerate(raw[3:], 3)
        ),
        "inconsistent controls",
    )
    check_reuse(raw[SOURCE.index(FIXED)])
    return {
        "phases": reclosure_details(
            raw,
            read(HERE / "recontact-analysis.json"),
            read(HERE / "reclosure-paths.json"),
        ),
        "fields": list(LABELS.values()),
        "stages": list(STAGE_NAMES.values()),
        "work": work_details(read(HERE / "loading-work.json"), raw),
        "versions": [
            {
                **extract(r),
                "source": f.name,
                "sha256": sha(f),
                "title": title,
                "note": note,
            }
            for r, (f, title, note) in zip(raw, CONDITIONS, strict=True)
        ],
    }


def render(data):
    page = TEMPLATE.read_text(encoding="utf8")
    require(page.count("__REPORT__") == 1, "missing report placeholder")
    raw = json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    return page.replace("__REPORT__", raw.replace("<", "\\u003c")).encode("utf8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    content = render(payload())
    with args.output.open("xb") as stream:
        stream.write(content)
