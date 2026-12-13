"""Evaluate the two rejected wider steps at the last r500 parent in isolation."""

import argparse
import shutil
import subprocess
from pathlib import Path

import late_switch
from compare import require
from experiment import ROOT, frozen, replay, sources
from retain import BINARY, execute

VERSION = "57473edf3039499f592842ef1b67626ff9764634"
MODE = "wider"


def driver():
    text = late_switch.driver().decode()
    for old, new in (
        (late_switch.MODE, MODE),
        ("drop_tolerance: 0.001,", "drop_tolerance: 0.0001,"),
        ("fill_limit: 200,", "fill_limit: 400,"),
        (
            "options.ilut_after_restarts = Some(3);",
            """options.ilut_after_restarts = Some(3);
    assert!(options.compensate_after_restarts.is_none());
    options.compensate_after_restarts = Some(3);""",
        ),
        (
            "saved.next_increment = case.settings.minimum_increment;",
            """for (target, reason) in [
        (4070., "GMRES iteration limit 3000; true residual=2.4450547182535317e-9"),
        (4072., "GMRES iteration limit 3000; true residual=1.5706495438976469e-9"),
    ] {
        let removed = saved.attempts.pop().unwrap();
        assert!(!removed.accepted && removed.committed_state_unchanged_on_rejection);
        assert_eq!(removed.progress_from, saved.progress);
        assert_eq!(removed.progress_to, target / 4096.);
        assert_eq!(removed.reason, reason);
    }
    assert_eq!(saved.attempts.len(), 99);
    assert_eq!(saved.attempts.last().unwrap().progress_to, saved.progress);
    assert!(saved.attempts.last().unwrap().accepted);
    saved.next_increment = 4. / 4096.;""",
        ),
        (
            "assert_eq!(report.attempts.len(), 102);",
            """assert!((100..=101).contains(&report.attempts.len()));
    for (i, item) in report.attempts[99..].iter().enumerate() {
        assert_eq!(item.progress_from, 4068. / 4096.);
        assert_eq!(item.progress_to, [4072.,4070.][i] / 4096.);
        assert!(item.accepted || item.committed_state_unchanged_on_rejection);
    }""",
        ),
        ("    assert_eq!(attempt.progress_to, last.progress_to);", ""),
    ):
        require(text.count(old) == 1, "unexpected driver site " + old)
        text = text.replace(old, new)
    return text.encode()


def solver():
    source = subprocess.check_output(
        ["git", "cat-file", "blob", VERSION + ":src/stages.rs"], cwd=ROOT
    )
    site = b"    while report.progress < 1. - 1e-12 {"
    require(source.count(site) == 1, "different gravity loop")
    stop = b"""
        if report.attempts.len() == 101 || model.stop_requested()? {
            report.failure_reason = Some("probe_limit".into());
            break;
        }"""
    return source.replace(site, site + stop) + b"\npub mod trial;\n"


def check(work):
    files = sources(work)
    linear = subprocess.check_output(
        ["git", "cat-file", "blob", VERSION + ":src/linalg.rs"], cwd=ROOT
    )
    require(
        (work / "src/stages.rs").read_bytes() == solver()
        and (work / "src/linalg.rs").read_bytes() == linear
        and (work / "src/stages/trial.rs").read_bytes() == driver()
        and replay.sha(work / "mesh.json")
        == late_switch.REFERENCE["files_sha256"]["mesh.json"]
        and replay.sha(work / "incomplete.json") == late_switch.FAILED,
        "different input or trial build",
    )
    return {
        "revision": VERSION,
        "binary": replay.sha(work / BINARY),
        "files": files,
        "input": late_switch.FAILED,
    }


def run(work, job):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.exists()
        and not work.is_relative_to(job),
        "new folder outside job",
    )
    late_switch.validate(job)
    trial = driver()
    stages = solver()
    frozen(work, VERSION)
    (work / "src/stages/trial.rs").write_bytes(trial)
    (work / "src/stages.rs").write_bytes(stages)
    shutil.copyfile(job / "inputs/mesh.json", work / "mesh.json")
    shutil.copyfile(job / "incomplete.json", work / "incomplete.json")
    execute(work, check, (MODE,))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("job", type=Path)
    args = cli.parse_args()
    run(args.work.resolve(), args.job.resolve())
