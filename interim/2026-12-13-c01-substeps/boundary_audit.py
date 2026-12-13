"""Audit optional boundary controls against the isolated reload and opening trials."""

import argparse
from pathlib import Path

import numpy as np
from assess import GRID, STAGES, audit_case, score
from boundary_options import folder, options, verify
from current_audit import replay
from opening import changed, location
from reload_pair_audit import stage_verdict
from roots_audit import audit_trace
from transfer import folder as original_opening
from transfer import transfer_case
from uniform import HERE, LEVELS, original, read, require, save, sha


def level(work, n, *, reduced):
    path = folder(work, n, reduced)
    case = options(n, reduced=reduced)
    entry, h = audit_case(path, n, case, original("original", n))
    entry["closing_audit"] = audit_trace(path, entry["trace_sha256"])
    return entry, h


def check_control(control, entry):
    # Input and binary identities necessarily change. Compare the actual
    # trials and all accepted results, including every field file digest.
    require(entry["complete"] and control["complete"], "incomplete control")
    for key in (
        "source_sha256",
        "attempts",
        "accepted",
        "trace_sha256",
        "dissipation_sha256",
        "stages",
        "fields",
        "reassembly",
        "closing_audit",
    ):
        require(entry[key] == control[key], "non-equivalent control: " + key)
    require(
        len(entry["fields"]["fields"]) == 22
        and entry["fields"]["count"] == len(STAGES) * GRID,
        "incomplete field coverage",
    )
    return {
        "input_sha256": entry["input_sha256"],
        "result_sha256": entry["result_sha256"],
        "reference_sha256": sha(HERE / "reload.json"),
        "trace_sha256": entry["trace_sha256"],
        "dissipation_sha256": entry["dissipation_sha256"],
        "attempts": entry["attempts"],
        "accepted": entry["accepted"],
        "identical_field_files": len(entry["fields"]["fields"]),
        "coordinates": entry["fields"]["count"],
    }


def control_check(work):
    build = verify(work)
    earlier = read(HERE / "reload.json")["levels"]["256"]
    entry, _ = level(work, 256, reduced=False)
    return {
        "driver_sha256": build["driver_sha256"],
        "source": build["source"],
        **check_control(earlier, entry),
    }


def split_trials(directory, entry):
    path = directory / "trace.jsonl"
    require(sha(path) == entry["trace_sha256"], "changed trace")
    rows = path.read_bytes().splitlines()
    require(len(rows) == entry["attempts"], "invalid trace length")
    prior = 0
    by_stage = {}
    for row, stage in zip(entry["stages"], STAGES, strict=True):
        count = row["attempts"]
        require(row["stage"] == stage, "stage order")
        by_stage[stage] = rows[prior : prior + count]
        prior += count
    require(prior == len(rows), "unassigned trace rows")
    return by_stage


def compare_stage(old, new):
    first = next((j for j, (a, b) in enumerate(zip(old, new), 1) if a != b), None)
    if first is None and len(old) != len(new):
        first = min(len(old), len(new)) + 1
    return {"first_different_trial": first, "before": len(old), "after": len(new)}


def changed_fields(a, b):
    require(
        a.shape == b.shape and a.shape[0] == GRID * len(STAGES), "invalid field layout"
    )
    return [
        name
        for i, name in enumerate(STAGES)
        if not np.array_equal(
            a[i * GRID : (i + 1) * GRID], b[i * GRID : (i + 1) * GRID]
        )
    ]


def contrast(reference, earlier, candidate, current, history):
    before = replay(reference, earlier)
    a, b = split_trials(reference, earlier), split_trials(candidate, current)
    fields = {}
    if current["complete"]:
        for name in before.meta["fields"]:
            stages = changed_fields(before.grid(name, GRID), history.grid(name, GRID))
            if stages:
                fields[name] = stages
    return {
        "trials": {stage: compare_stage(a[stage], b[stage]) for stage in STAGES},
        "changed_fields_by_stage": fields if current["complete"] else None,
    }


def audit(work, base=None):
    build = verify(work)
    prior = [read(HERE / name) for name in ("transfer.json", "opening-comparison.json")]
    result = {"control": control_check(work), "levels": {}, "comparisons": {}}
    histories = []
    for n in LEVELS:
        key = str(n)
        current, h = level(work, n, reduced=True)
        result["levels"][key] = current
        histories.append(h)
        if base is None:
            continue
        desc = {}
        for label, where, expected, source in (
            ("original", original_opening(base, n), transfer_case(n), prior[0]),
            ("quarter", location(base, n), changed(n), prior[1]),
        ):
            earlier = source["levels"][key]
            require(
                sha(where / "input.json") == earlier["input_sha256"]
                and read(where / "input.json") == expected,
                "wrong opening control",
            )
            desc[label] = contrast(where, earlier, folder(work, n, True), current, h)
        result["comparisons"][key] = desc
    result.update(score(histories))
    result["verdict"] = stage_verdict(result)
    result["prior_verdicts"] = [stage_verdict(p) for p in prior]
    require(build == verify(work), "changed build")
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("out", type=Path)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument(
        "--score",
        action="store_true",
        help="recheck all three levels without archived control histories",
    )
    mode.add_argument(
        "--compare",
        type=Path,
        help="80 percent opening controls, after all levels finish",
    )
    a = p.parse_args()
    w = a.work.resolve()
    if a.compare:
        result = audit(w, a.compare.resolve())
    elif a.score:
        result = audit(w)
    else:
        result = control_check(w)
    save(a.out, result)
    if "verdict" in result:
        print("Common coordinates:", result["common_coordinates"])
        print(
            "Whole-path fields meeting the criterion:",
            result["meets_on_prefix"],
            "/ 22",
        )
        print("Stage results:", result["verdict"])
    else:
        print(result)
