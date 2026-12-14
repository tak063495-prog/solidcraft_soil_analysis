"""Prepare the original 661-point comparison and audit the uninterrupted branch replay."""

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

from audit_level import (
    HERE,
    LEVEL,
    RECHECK_R500,
    REFERENCE,
    ROOT,
    case_bytes,
    checked_variant,
    prepare,
    sha,
    summarize,
)
from retain import retain, verify

LINEAR = HERE.parent / "2026-12-13-slope-linear"
NAMES = ("mesh.json", "case.json", "ground.json")
SOLVER = "target/release/examples/replay" + (".exe" if sys.platform == "win32" else "")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def stage(work, series):
    require(
        series.is_relative_to((ROOT / "runs").resolve())
        and not series.exists()
        and not series.is_relative_to(work),
        "new comparison directory required",
    )
    prepare(series, 1, REFERENCE)
    sub = series / RECHECK_R500
    sub.mkdir()
    for key in (*NAMES, "reference-map.json", "parent-quads.json"):
        raw = (series / LEVEL / key).read_bytes()
        if key == "case.json":
            raw = case_bytes(raw, RECHECK_R500)
        if key in NAMES:
            require(raw == (work / key).read_bytes(), "changed input " + key)
        (sub / key).write_bytes(raw)
    checked_variant(series, RECHECK_R500)
    print(sub)


def grade(work, series, held, report, destination):
    require(
        __debug__ and not report.exists() and not destination.exists(),
        "new reports and assertions required",
    )
    subprocess.run(
        [sys.executable, LINEAR / "bridge_hold.py", work, held, "4096", "--check"],
        check=True,
    )
    receipt = json.loads((held / "receipt.json").read_bytes())
    sub, _, _ = checked_variant(series, RECHECK_R500)
    for key in NAMES:
        require(sha(sub / key) == sha(work / key), "unexpected verification case")
    solver = work / SOLVER
    require(
        receipt["recomputed"]["complete"]
        and receipt["recomputed"]["identity"]["solver_binary_sha256"] == sha(solver),
        "different producer",
    )
    result = sub / "result.json"
    if not result.exists():
        with (held / "result.json").open("rb") as source, result.open("xb") as stream:
            shutil.copyfileobj(source, stream)
    require(sha(result) == receipt["result"], "different held result")
    row = summarize(series, RECHECK_R500, solver, report)
    require(
        row["files_sha256"]["result.json"] == receipt["result"]
        and row["original_level"] is False
        and row["independent_audit_passed"]
        and row["accepted"] == 122
        and row["rejected"] == 7,
        "wrong level or history",
    )
    retain(report, destination)
    verify(destination)
    print(row["five_percent_verdict"], row["displacement_sample_relative_L2_per_depth"])
    return row["five_percent_verdict"]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    actions = cli.add_subparsers(dest="mode", required=True)
    for key in ("prepare", "grade"):
        cmd = actions.add_parser(key)
        names = (
            ("work", "series")
            if key == "prepare"
            else ("work", "series", "held", "report", "destination")
        )
        for name in names:
            cmd.add_argument(name, type=lambda p: Path(p).resolve())
    args = vars(cli.parse_args())
    if args.pop("mode") == "prepare":
        stage(**args)
    else:
        raise SystemExit(0 if grade(**args) == "pass" else 1)
