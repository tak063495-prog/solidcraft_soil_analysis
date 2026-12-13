"""Test whether a validated generation-15 origin tolerates larger increments."""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

from compare import load, require
from experiment import HERE, ROOT, replay, sources
from parent_probe import TRIAL, controls, expected

EVIDENCE = HERE / "growth-evidence"
PINS = {
    "origin.json": "36b75515c20b157201e252d45251fd210f3209c4d2339c9bfc783d190c3684f5",
    "target.json": "abcbe8316a5d6b96290755ee836b275ec6ea994a00c228a1140324af81a41348",
    "live.jsonl": "f4d19b6fa2f8302ab771b4de1862097d7442f3baceb1a5a42c47a85be77ed675",
}
PLAN = ["x2", "x4", "x8"]
BEGIN = 0.5615234375
END = 0.5693359375
STAGES = "src/stages.rs"
MARK = b"    while report.progress < 1. - 1e-12 {"
INJECTION = b"""    // Private fixed-width probe after normal recovery verification.
    assert_eq!(report.progress, 0.5615234375);
    assert_eq!(report.next_increment, 1. / 1024.);
    assert!(global_control.is_none());
    report.next_increment *= trial::factor() as f64;
    while report.progress < 1. - 1e-12 {
        if report.attempts.last().is_some_and(|a| !a.accepted) {
            report.failure_reason = Some("growth_trial_rejected".into());
            break;
        }"""


def records():
    job, old = controls()
    for key, digest in PINS.items():
        require(replay.sha(EVIDENCE / key) == digest, "changed " + key)
    a, b = [load(EVIDENCE / p) for p in ("origin.json", "target.json")]
    require(
        a["job_id"] == b["job_id"] == job["job_id"]
        and (a["generation"], b["generation"]) == (15, 16)
        and a["checkpoint"] == "recovery-checkpoint-1.json"
        and b["checkpoint"] == "recovery-checkpoint-0.json",
        "wrong span",
    )
    return job, old, a, b


def trial():
    _, old, a, b = records()
    parent = (HERE / "parent.rs").read_text(encoding="utf8")
    start = parent[: parent.index("    let held_out = ")]
    for k, v in [
        (old["checkpoint"], a["checkpoint"]),
        (old["checkpoint_sha256"], a["checkpoint_sha256"]),
        (old["run_sha256"], a["run_sha256"]),
        ("let mut case = run.case;", "let case = run.case;"),
        ("0.4755859375", str(BEGIN)),
        ("attempts.len(), 37", "attempts.len(), 125"),
        ("count(), 32", "count(), 120"),
    ]:
        require(start.count(k) == 1, "unexpected anchor")
        start = start.replace(k, v)
    tail = (HERE / "growth_tail.rs.inc").read_text(encoding="utf8")
    return (
        start
        + tail.replace("TARGET_HASH", b["checkpoint_sha256"]).replace(
            "TARGET_RUN", b["run_sha256"]
        )
    ).encode()


def injected(raw):
    require(
        raw.count(MARK) == 1 and b"trial::factor()" not in raw,
        "unknown equilibrium loop",
    )
    return raw.replace(MARK, INJECTION)


def manifest():
    pins = expected()
    # Keep archived audits independent of later changes to the production tree.
    pins[STAGES] = "30578c9de7607546065a82df10f27ce195b0db21a813a6c93a493e2c9530e8d5"
    pins[TRIAL] = hashlib.sha256(trial()).hexdigest()
    return pins


def check_inputs(mesh, first, last):
    job, _, a, b = records()
    require(
        replay.sha(mesh) == job["binding"]["files_sha256"]["inputs/mesh.json"],
        "changed mesh",
    )
    for src, rec in ((first, a), (last, b)):
        require(
            replay.sha(src / rec["checkpoint"]) == rec["checkpoint_sha256"],
            "wrong recovery file",
        )


def binary(work):
    return (
        work
        / "target/release/examples"
        / ("replay.exe" if sys.platform == "win32" else "replay")
    )


def prepare(
    work, mesh, first, last, *, transform=injected, expected_files=manifest, plan=PLAN
):
    check_inputs(mesh, first, last)
    pins = expected_files()
    replay.assemble(work)
    require(replay.sha(work / STAGES) == expected()[STAGES], "changed stages")
    (work / TRIAL).write_bytes(trial())
    (work / STAGES).write_bytes(transform((work / STAGES).read_bytes()))
    require(sources(work) == pins, "unexpected source change")
    data = work / "data"
    data.mkdir()
    _, _, a, b = records()
    for path in [mesh, first / a["checkpoint"], last / b["checkpoint"]]:
        shutil.copyfile(path, data / path.name)
    check_inputs(data / "mesh.json", data, data)
    subprocess.run(
        ["cargo", "build", "--locked", "--offline", "--release", "--example", "replay"],
        cwd=work,
        check=True,
    )
    require(sources(work) == pins, "changed build")
    metadata = {
        "files": pins,
        "binary": replay.sha(binary(work)),
        "plan": plan,
        "pins": PINS,
    }
    (work / "build.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf8", newline="\n"
    )


def verify(work, *, expected_files=manifest, plan=PLAN):
    build = load(work / "build.json")
    require(
        build["files"] == expected_files() == sources(work)
        and build["pins"] == PINS
        and build["plan"] == plan
        and build["binary"] == replay.sha(binary(work)),
        "changed experiment",
    )
    data = work / "data"
    check_inputs(data / "mesh.json", data, data)
    return build


def execute(work, key, *, verify_run=verify):
    require(key in PLAN and not (work / "stop").exists(), "unplanned or stopped")
    verify_run(work)
    with (work / (key + ".jsonl")).open("xb") as f:
        subprocess.run(
            [binary(work), work / "data", "h9"],
            stdout=f,
            env={**os.environ, "SC_GROWTH": key},
            check=True,
        )
    verify_run(work)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--prepare", nargs=3, type=Path, metavar=("MESH", "FIRST", "LAST")
    )
    group.add_argument("--run", choices=PLAN)
    args = parser.parse_args()
    root = (ROOT / "runs").resolve()
    work = args.work.resolve()
    require(
        work.is_relative_to(root)
        and work != root
        and not os.environ.get("CARGO_TARGET_DIR"),
        "private build required",
    )
    if args.prepare:
        prepare(work, *args.prepare)
    else:
        execute(work, args.run)
