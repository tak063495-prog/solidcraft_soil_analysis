"""Compare accepted geostatic work on matched 1,200-element slope load intervals."""

import argparse
import json
import sys
from pathlib import Path

from audit_level import HERE, ROOT, SECANT, sha
from audit_managed import original, require
from retain import verify

sys.path.insert(0, str(ROOT / "scripts"))
from slope_section import checked_history, read_snapshot, verified_job

BASE = HERE / "xy1-ny1"
RECEIPT = HERE / "secant-input.json"


def read(path):
    return json.loads(path.read_bytes())


def accepted(steps, end):
    """Rejected attempts do not consistently retain a Newton ledger in older runs."""
    cursor = 0.0
    rows = []
    rejected = []
    for a in steps:
        require(
            a["stage"] == "geostatic_equilibration"
            and a["progress_from"] == cursor
            and cursor < a["progress_to"] <= 1
            and type(a["accepted"]) is bool,
            "invalid load sequence",
        )
        if not a["accepted"]:
            require(a["committed_state_unchanged_on_rejection"] is True, "rollback")
            rejected.append([cursor, a["progress_to"]])
            continue
        linear = a["linear_solves"]
        count = a["newton_iterations"]
        require(
            type(count) is int
            and 0 <= count == len(linear) <= 35
            and 0 <= a["relative_force_residual"] <= 1e-8
            and all(
                0 <= r["true_relative_residual"] <= 1e-10
                and 0 <= r["iterations"] <= 3000
                for r in linear
            ),
            "unverified accepted step",
        )
        cursor = a["progress_to"]
        rows.append(
            {
                "progress": cursor,
                "newton": count,
                "gmres": sum(r["iterations"] for r in linear),
                "force": a["relative_force_residual"],
                "max_linear": max(
                    (r["true_relative_residual"] for r in linear), default=None
                ),
            }
        )
        if cursor >= end:
            break
    require(cursor == end and rows, "no common accepted endpoint")
    return {
        "rows": rows,
        "rejections": rejected,
        "corrections": sum(row["newton"] for row in rows),
        "iterations": sum(row["gmres"] for row in rows),
    }


def bound(job, receipt):
    binding, status = original(job)
    require(
        status["job_id"] == receipt["job_id"]
        and sha(job / "job.json") == receipt["binding_sha256"]
        and binding["identity"] == receipt["identity"]
        and receipt["folder"] == SECANT
        and receipt["source_level"] == "xy1-ny1"
        and receipt["geostatic_secant"] is True
        and receipt["original_level"] is False,
        "different predictor job",
    )
    return binding


def study(reference, job, archive, complete):
    verify(BASE)
    info = read(BASE / "level.json")
    before = info["files_sha256"]["result.json"]
    require(sha(reference) == before, "different reference result")
    left = read(reference)
    receipt = read(RECEIPT)
    binding = bound(job, receipt)
    if complete:
        verify(archive)
        level = read(archive / "level.json")
        source = read(archive / "source.json")
        digest = sha(job / "result.json")
        require(
            level["folder"] == SECANT
            and level["independent_audit_passed"] is True
            and level["files_sha256"]["result.json"]
            == digest
            == source["result_sha256"]
            and source["level_sha256"] == sha(archive / "level.json")
            and source["job_id"] == receipt["job_id"],
            "expected matching independent audit",
        )
        right = read(job / "result.json")
        require(
            right["complete"] is True
            and right["geostatic"]["complete"] is True
            and right["geostatic"].get("secant_previous") is None,
            "unfinished run",
        )
        require(right["geostatic"]["progress"] == 1.0, "incomplete gravity")
    else:
        require(
            sha(archive / "job.json") == receipt["binding_sha256"], "wrong recovery"
        )
        record = verified_job(
            (archive / "job.json").read_bytes(), receipt["files_sha256"]["mesh.json"]
        )
        rec, right = read_snapshot(archive, record)
        digest = rec["checkpoint_sha256"]
        checked_history(right, 8 * rec["generation"], [])
    a, b = left["geostatic"], right["geostatic"]
    settings = left["case"]["settings"] | {"geostatic_secant": True}
    require(
        left["case"] | {"settings": settings} == right["case"]
        and left["ground"] == right["ground"]
        and left["integration_points"] == right["integration_points"]
        and a["seed"] == b["seed"]
        and a["initial_holding_load_kn"] == b["initial_holding_load_kn"]
        and right["provenance"] == binding["identity"]
        and left["provenance"]["solver_binary_sha256"] == info["solver_binary_sha256"],
        "different geometry, seed, or controls",
    )
    end = b["progress"]
    old = accepted(a["attempts"], end)
    new = accepted(b["attempts"], end)
    result = {
        "original_result_sha256": before,
        "diagnostic_sha256": digest,
        "progress": end,
        "complete": complete,
        "original": old,
        "secant": new,
        "same_accepted_coordinates": [r["progress"] for r in old["rows"]]
        == [r["progress"] for r in new["rows"]],
        "five_percent_verdict": level["five_percent_verdict"]
        if complete
        else "indeterminate",
    }
    if complete:
        result["fields"] = endpoint(a["last_committed"], b["last_committed"])
    return result


def endpoint(a, b):
    sys.path.insert(0, str(HERE.with_name("2026-12-13-slope-linear")))
    from span_fields import MATERIAL, categorical, numeric

    left, right = a["material_states"], b["material_states"]
    require(
        len(left) == len(right) == 32400
        and a["stage_progress"] == b["stage_progress"] == 1.0
        and a["active_elements"] == b["active_elements"] == [True] * 1200
        and a["applied_nodal_load_kn"] == b["applied_nodal_load_kn"],
        "different load or layout",
    )
    result = {
        "displacement_m": numeric(a["displacement_m"], b["displacement_m"], (2583, 3))
    }
    for name, shape in MATERIAL.items():
        result[name] = numeric(
            [v[name] for v in left], [v[name] for v in right], (32400, *shape[1:])
        )
    result["last_return"] = categorical(
        [v["last_return"] for v in left], [v["last_return"] for v in right]
    )
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("reference", "job", "archive", "output"):
        cli.add_argument(k, type=Path)
    cli.add_argument(
        "--complete",
        action="store_true",
        help="use a retained independent audit instead of an intermediate snapshot",
    )
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = study(
        args.reference.resolve(),
        args.job.resolve(),
        args.archive.resolve(),
        args.complete,
    )
    if args.check:
        require(read(args.output) == data, "different work comparison")
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(data, indent=2, allow_nan=False), file=f)
    print(
        data["progress"],
        data["same_accepted_coordinates"],
        data["five_percent_verdict"],
    )
    for key in ("original", "secant"):
        print(
            key,
            len(data[key]["rows"]),
            len(data[key]["rejections"]),
            data[key]["corrections"],
            data[key]["iterations"],
        )
