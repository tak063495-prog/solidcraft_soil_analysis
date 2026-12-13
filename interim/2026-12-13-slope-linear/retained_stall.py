"""Reproduce 4016 -> 4017 from the failed retained-iterate job in isolation."""

import argparse
import shutil
from pathlib import Path

from compare import load, require
from experiment import HERE, PREVIOUS, ROOT, frozen, replay, sources
from retain import BINARY, execute
from retain_current import VERSION, original_solver
from stall import FAILED as OLD_FAILED
from stall import LAST as OLD_LAST

REFERENCE = load(PREVIOUS / "retain-r180-input.json")
FAILED = "4b4f79bb7d263d9cd530efe55db8d8ed2b54c87a2f0059c37e5020fc982a1239"
STREAM = "911f46411ba46343fc77815cfb5b92c2a20ecd40d828ca0caa15c5c76a5586e3"
LAST = "GMRES iteration limit 3000; true residual=3.0954910990279434e-2"
MODES = ("original", "long", "maximum", "ilut")


def driver():
    text = (HERE / "stall_trial.rs").read_text(encoding="utf8")
    for old, new, count in (
        ('"cm" => ("cm", 180),', '"maximum" => ("natural", 500),', 1),
        ('"rcm" => ("rcm", 180),', '"ilut" => ("natural", 180),', 1),
        ("    crate::linalg::stall_order::ORDER.set(order).unwrap();", "", 1),
        (OLD_FAILED, FAILED, 1),
        (OLD_LAST, LAST, 1),
        ("attempts.len(), 190", "attempts.len(), 157", 2),
        ("count(), 182", "count(), 149", 1),
        ("4017. / 4096.", "4016. / 4096.", 1),
        ("4018. / 4096.", "4017. / 4096.", 1),
        (
            "let mut case = run.case;",
            "let mut case = run.case;\n    assert!(case.settings.geostatic_retain_iterate);",
            1,
        ),
        (
            "options.restart = restart;",
            """options.restart = restart;
    if mode == "ilut" {
        options.ilut = Some(crate::linalg::IlutOptions {
            drop_tolerance: 0.001,
            fill_limit: 200,
        });
    }""",
            1,
        ),
    ):
        require(text.count(old) == count, "unrecognized trial code: " + old)
        text = text.replace(old, new)
    return text.encode()


def validate(job):
    meta = load(job / "job.json")
    status = load(job / "status.json")
    binding = meta["binding"]
    require(
        meta["job_id"] == status["job_id"] == REFERENCE["job_id"]
        and binding["identity"] == REFERENCE["identity"]
        and binding["parent_job_id"] is None
        and binding["checkpoint_interval"] == 8
        and status["state"] == "failed"
        and status["artifact"] == "incomplete.json"
        and status["artifact_sha256"] == FAILED == replay.sha(job / "incomplete.json")
        and status["progress_events"] == 2183
        and status["last_progress"]["reason"] == LAST
        and status["last_progress"]["progress"] == 4017 / 4096
        and replay.sha(job / "progress.jsonl") == STREAM,
        "different retained stop",
    )
    files = {
        "inputs/" + key: REFERENCE["files_sha256"][key]
        for key in ("mesh.json", "ground.json", "case.json")
    }
    files["solver/soil-fem-3d.exe"] = REFERENCE["identity"]["solver_binary_sha256"]
    require(
        binding["files_sha256"] == files
        and all(replay.sha(job / k) == v for k, v in files.items()),
        "different binding",
    )


def check(work):
    files = sources(work)
    require(
        replay.sha(work / "mesh.json") == REFERENCE["files_sha256"]["mesh.json"]
        and replay.sha(work / "incomplete.json") == FAILED
        and files["src/stages.rs"] == original_solver()
        and (work / "src/stages/trial.rs").read_bytes() == driver(),
        "unexpected retained probe",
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
    require(replay.sha(work / "src/stages.rs") == original_solver(), "changed solver")
    shutil.copyfile(job / "inputs/mesh.json", work / "mesh.json")
    shutil.copyfile(job / "incomplete.json", work / "incomplete.json")
    execute(work, check, MODES)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("job", type=Path)
    a = cli.parse_args()
    run(a.work.resolve(), a.job.resolve())
