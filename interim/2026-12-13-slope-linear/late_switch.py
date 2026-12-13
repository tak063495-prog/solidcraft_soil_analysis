"""Isolate the 4068/4096 r500 parent, switching only after 1500 iterations."""

import argparse
import shutil
import subprocess
from pathlib import Path

import retained_stall
from compare import load, require
from experiment import HERE, PREVIOUS, ROOT, frozen, replay, sources
from retain import BINARY, execute
from switch import VERSION

REFERENCE = load(PREVIOUS / "recheck-r500-input.json")
FAILED = "a130c8afdcdaeb012445ad37cbd5262a21a05f652e70a92362cb45461b336dfb"
STREAM = "b413ce9cd1632373fe51707dc5fd7f9b2ee0e5db7f43eadcdc831f7ab902e6a1"
LAST = "GMRES iteration limit 3000; true residual=6.788986301268769e-10"
MODE = "r500_switch"


def driver():
    code = (HERE / "stall_trial.rs").read_text(encoding="utf8")
    start = code.index("    let (order, restart)")
    end = code.index("    let trace", start)
    code = (
        code[:start]
        + '    assert_eq!(mode, "r500_switch");\n    let order = "natural";\n'
        + code[end:]
    )
    for old, new, count in (
        (retained_stall.OLD_FAILED, FAILED, 1),
        (retained_stall.OLD_LAST, LAST, 1),
        ("attempts.len(), 190", "attempts.len(), 102", 2),
        ("count(), 182", "count(), 94", 1),
        ("4017. / 4096.", "4068. / 4096.", 1),
        ("4018. / 4096.", "4069. / 4096.", 1),
        ("options.restart, 180", "options.restart, 500", 1),
        (
            "options.restart = restart;",
            """assert!(options.ilut_after_restarts.is_none());
    options.ilut = Some(crate::linalg::IlutOptions {
        drop_tolerance: 0.001,
        fill_limit: 200,
    });
    options.ilut_after_restarts = Some(3);
    assert!(case.settings.geostatic_retain_iterate && case.settings.geostatic_recheck_step);""",
            1,
        ),
    ):
        require(code.count(old) == count, "unexpected probe site " + old)
        code = code.replace(old, new)
    return code.encode()


def validate(job):
    meta = load(job / "job.json")
    status = load(job / "status.json")
    b = meta["binding"]
    files = {
        "inputs/" + k: REFERENCE["files_sha256"][k]
        for k in ("mesh.json", "ground.json", "case.json")
    }
    files["solver/soil-fem-3d.exe"] = REFERENCE["identity"]["solver_binary_sha256"]
    require(
        meta["job_id"] == status["job_id"] == REFERENCE["job_id"]
        and b["identity"] == REFERENCE["identity"]
        and b["parent_job_id"] is None
        and b["checkpoint_interval"] == 8
        and b["files_sha256"] == files
        and all(replay.sha(job / k) == v for k, v in files.items())
        and status["state"] == "failed"
        and status["artifact"] == "incomplete.json"
        and status["artifact_sha256"] == FAILED == replay.sha(job / "incomplete.json")
        and status["last_progress"]["reason"] == LAST
        and status["last_progress"]["progress"] == 4069 / 4096
        and status["progress_events"] == 1770
        and replay.sha(job / "progress.jsonl") == STREAM,
        "different r500 stop",
    )


def check(work):
    files = sources(work)
    for path, suffix in (
        ("src/linalg.rs", b""),
        ("src/stages.rs", b"\npub mod trial;\n"),
    ):
        original = subprocess.check_output(
            ["git", "cat-file", "blob", VERSION + ":" + path], cwd=ROOT
        )
        require(
            (work / path).read_bytes() == original + suffix, "different solver " + path
        )
    require(
        (work / "src/stages/trial.rs").read_bytes() == driver()
        and replay.sha(work / "mesh.json") == REFERENCE["files_sha256"]["mesh.json"]
        and replay.sha(work / "incomplete.json") == FAILED,
        "changed input or trial",
    )
    return {
        "revision": VERSION,
        "binary": replay.sha(work / BINARY),
        "files": files,
        "input": FAILED,
    }


def run(work, job):
    root = (ROOT / "runs").resolve()
    require(
        work.is_relative_to(root)
        and not work.exists()
        and not work.is_relative_to(job),
        "fresh directory in runs",
    )
    validate(job)
    code = driver()
    frozen(work, VERSION)
    (work / "src/stages/trial.rs").write_bytes(code)
    shutil.copyfile(job / "inputs/mesh.json", work / "mesh.json")
    shutil.copyfile(job / "incomplete.json", work / "incomplete.json")
    execute(work, check, (MODE,))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("job", type=Path)
    args = cli.parse_args()
    run(args.work.resolve(), args.job.resolve())
