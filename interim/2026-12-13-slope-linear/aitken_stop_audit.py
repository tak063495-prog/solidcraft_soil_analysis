"""Verify the full 35-correction Aitken prefix before evaluating extra corrections."""

import argparse
import hashlib
import json
import shutil
import tempfile
from pathlib import Path

from aitken_stop import FILES, JOB, REV, replay, validate
from compare import canonical, check_history, events, load, require
from parent_audit import untimed

PARENT = "70233988eebf4da47b9f5b4c87a07f70e9c481e7f4b905905b1e05a4053035e2"
ATTEMPTS = "f62907293bf9faff1550f8a38348faea0e1b6a7c90a26e36413e3e156afc342c"
LAST = "702bd9d64ea47bd21b628fb95800aa651a85b04879f322c71e18105ef1e10679"
MANIFEST = "24d5a2e57954c5db83acc9b2abcee7037807c2dc606ec91ddf138bdfcd5dcbad"
START = 2984 / 4096
GOAL = 2985 / 4096


def original(folder):
    for name, digest in (
        ("last.jsonl", LAST),
        ("case.json", FILES["inputs/case.json"]),
        ("status.json", FILES["status.json"]),
    ):
        require(replay.sha(folder / name) == digest, "different " + name)
    status = load(folder / "status.json")
    entries = events(folder / "last.jsonl")
    require(
        len(entries) == 220
        and status["state"] == "failed"
        and status["job_id"] == JOB
        and status["artifact_sha256"] == FILES["incomplete.json"]
        and status["progress_events"] == 10398
        and all(
            item["sequence"] == index and item["job_id"] == JOB
            for index, item in enumerate(entries, 10179)
        ),
        "incorrect terminal attempt",
    )
    accepted, *rejections = [item["progress"] for item in entries]
    require(
        accepted["kind"] == "accepted" and accepted["progress"] == START, "wrong parent"
    )
    trials = []
    for i, denominator in enumerate((1024, 2048, 4096)):
        trial = rejections[i * 73 : (i + 1) * 73]
        require(
            trial[0]["kind"] == "attempt_started"
            and trial[-1]["kind"] == "rejected"
            and all(event["progress"] == START + 1 / denominator for event in trial)
            and all(
                event["kind"] == "newton" and event["newton_iteration"] == j
                for j, event in enumerate(trial[1:-1:2])
            ),
            "different cutback history",
        )
        trials.append(trial)
    require(
        trial[0]["kind"] == "attempt_started"
        and all(event["progress"] == GOAL for event in trial)
        and trial[-2]["newton_iteration"] == 35
        and trial[-2]["relative_force_residual"] == 3.3796258007767924e-8
        and trial[-1] == status["last_progress"]
        and trial[-1]["kind"] == "rejected",
        "different stopping point",
    )
    return trials


def compare(folder, rows):
    reference = original(folder)[-1][:-1]
    build = load(folder / "build.json")
    require(
        build["revision"] == REV
        and hashlib.sha256(canonical(build["files"])).hexdigest() == MANIFEST,
        "changed diagnostic code",
    )
    settings = load(folder / "case.json")["settings"]
    require(settings["maximum_newton_iterations"] == 35, "different original budget")
    settings["maximum_newton_iterations"] = 60
    expected = {
        "kind": "source",
        "mode": "n60",
        "parent": PARENT,
        "prefix": ATTEMPTS,
        "result": FILES["incomplete.json"],
        "settings": settings,
        "binary": build["binary"],
    }
    return check_extension(rows, reference, expected)


def check_extension(rows, reference, expected):
    """Require full agreement through the original decision point."""
    require(
        canonical(rows[0]) == canonical(expected), "different initial state or options"
    )
    require(
        len(rows) >= len(reference) + 3
        and canonical(untimed(rows[1 : 1 + len(reference)]))
        == canonical(untimed(reference)),
        "changed 35-correction prefix",
    )
    result = check_history(rows, "ilu0", reference[:2], START, 60)
    if not result["accepted"] and result["newton"] == 60:
        label = (
            "numerical solve failed: Newton iteration limit; material force residual="
        )
        require(
            rows[-1]["reason"].startswith(label)
            and float(rows[-1]["reason"][len(label) :]) == result["final_force"]
            and rows[-1]["force"] is rows[-1]["newton"] is None
            and rows[-2]["relative_force_residual"]
            is rows[-2]["newton_iteration"]
            is None,
            "inconsistent terminal residual",
        )
    solves = [r["linear_solve"] for r in rows[1:-1] if r["kind"] == "linear_solved"]
    for info in solves:
        require(
            info["restarts"] == (info["iterations"] - 1) // 60
            and info["matrix_storage_bytes"] == 14100232
            and info["workspace_storage_bytes"] == 34224232,
            "inconsistent linear solve",
        )
    forces = [r["relative_force_residual"] for r in rows[1:-1] if r["kind"] == "newton"]
    return {
        "start": START,
        "target": reference[0]["progress"],
        "original_job": FILES,
        "matched_events": len(reference),
        "reason": rows[-1]["reason"],
        "force_from_35": forces[35:],
        "extra_completed_gmres_iterations": sum(
            info["iterations"] for info in solves[35:]
        ),
        **result,
    }


def verify(folder):
    return {
        **compare(folder, events(folder / "n60.jsonl")),
        "build_sha256": replay.sha(folder / "build.json"),
        "trace_sha256": replay.sha(folder / "n60.jsonl"),
    }


def retain(job, work, output):
    validate(work, job)
    require(not output.exists(), "new evidence directory required")
    with tempfile.TemporaryDirectory(dir=output.parent) as temp:
        folder = Path(temp)
        for name in ("build.json", "n60.jsonl"):
            shutil.copyfile(work / name, folder / name)
        for name in ("inputs/case.json", "status.json"):
            shutil.copyfile(job / name, folder / Path(name).name)
        lines = (job / "progress.jsonl").read_bytes().splitlines(keepends=True)
        (folder / "last.jsonl").write_bytes(b"".join(lines[-220:]))
        report = verify(folder)
        with (folder / "summary.json").open(
            "x", encoding="utf8", newline="\n"
        ) as stream:
            print(json.dumps(report, indent=2, allow_nan=False), file=stream)
        shutil.copytree(folder, output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--retain", nargs=2, metavar=("JOB", "WORK"), type=Path)
    args = parser.parse_args()
    if args.retain:
        retain(*(p.resolve() for p in args.retain), args.evidence.resolve())
    report = verify(args.evidence)
    require(
        canonical(report) == canonical(load(args.evidence / "summary.json")),
        "changed results",
    )
    print(
        report["matched_events"],
        report["accepted"],
        report["newton"],
        report["final_force"],
    )
