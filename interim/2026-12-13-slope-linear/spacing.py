"""Compare fixed geostatic widths on the archived 62.5 to 65.625 percent interval."""

import argparse
import hashlib
import shutil
import subprocess
from pathlib import Path

from compare import load, require
from experiment import ROOT, frozen, replay, sources
from retain import BINARY, DIGEST, REFERENCE, RUN, entry, execute
from retain_current import VERSION

JOB = "e242f9631b21dd33717e7930905b028961a74d14231c11350801a8c21f15ca2f"
ORIGIN = "7353c7a2dbf84646074d1d23d50420691294673a7a3b2c2fd386903183b82c20"
ORIGIN_RUN = "de7497d9d160a506940208c2885485a6ffb10512bfb486bcc8481cf51dc1ad5d"
ENDPOINT = "35ed9d259d49eea8c49ada655e999c86e37d8b0a0acaebc8f682f74bc485beb2"
MODES = ("fine", "coarse")
START = 0.625
END = 0.65625


def driver():
    text = entry(19).decode()
    for old, new in (
        (DIGEST, ORIGIN),
        (RUN, ORIGIN_RUN),
        (
            'assert_eq!(mode, "retain");',
            'let count_limit = match mode { "coarse" => 4, "fine" => 16, _ => panic!("unexpected width") };',
        ),
        ("count, 156", "count, 59"),
        ("!a.accepted).count(), 4", "!a.accepted).count(), 3"),
        ("0.947265625", "0.625"),
        ("1. / 512.", "1. / 256."),
        (
            "let old = run.geostatic.unwrap();",
            "assert!(settings.geostatic_retain_iterate);\n    let old = run.geostatic.unwrap();",
        ),
        ("Some(old), Some(8)", "Some(old), Some(count_limit)"),
        (
            'directory.join("candidate-fields.json")',
            'directory.join(format!("{mode}-fields.json"))',
        ),
    ):
        require(text.count(old) == 1, "unexpected probe")
        text = text.replace(old, new)
    return text.encode()


def solver():
    # Restrict the change to the diagnostic build, after validating the entire
    # saved history. An unsuccessful trial ends that fixed-width experiment.
    code = (
        subprocess.check_output(
            ["git", "cat-file", "blob", VERSION + ":src/stages.rs"], cwd=ROOT
        )
        + b"\npub mod trial;\n"
    )
    site = b"    while report.progress < 1. - 1e-12 {"
    require(code.count(site) == 1, "unexpected continuation")
    return code.replace(
        site,
        b"""    assert_eq!(report.progress, 0.625);
    assert_eq!(report.next_increment, 1. / 256.);
    report.next_increment = match limit {
        Some(4) => 1. / 128.,
        Some(16) => 1. / 512.,
        _ => panic!("unexpected diagnostic interval"),
    };
    while report.progress < 1. - 1e-12 {
        if !report.attempts.last().unwrap().accepted {
            report.failure_reason = Some("fixed width rejected".into());
            break;
        }""",
    )


def check(work):
    files = sources(work)
    require(
        replay.sha(work / "mesh.json") == REFERENCE["files_sha256"]["mesh.json"]
        and replay.sha(work / "origin.json") == ORIGIN
        and files["src/stages.rs"] == hashlib.sha256(solver()).hexdigest()
        and (work / "src/stages/trial.rs").read_bytes() == driver(),
        "different diagnostic input",
    )
    return {
        "revision": VERSION,
        "files": files,
        "binary": replay.sha(work / BINARY),
        "checkpoint": ORIGIN,
    }


def run(work, mesh, folder):
    root = (ROOT / "runs").resolve()
    require(
        work.is_relative_to(root) and work != root and not work.exists(),
        "new work directory under runs required",
    )
    require(replay.sha(mesh) == REFERENCE["files_sha256"]["mesh.json"], "wrong mesh")
    for g, expected in ((7, ORIGIN), (8, ENDPOINT)):
        src = folder / f"generation-{g}"
        rec = load(src / "recovery.json")
        require(
            rec["generation"] == g
            and rec["job_id"] == JOB
            and rec["checkpoint"] == f"recovery-checkpoint-{g % 2}.json"
            and rec["checkpoint_sha256"]
            == expected
            == replay.sha(src / rec["checkpoint"]),
            "wrong parent or endpoint",
        )
    main = driver()
    code = solver()
    frozen(work, VERSION)
    (work / "src/stages/trial.rs").write_bytes(main)
    (work / "src/stages.rs").write_bytes(code)
    shutil.copyfile(mesh, work / "mesh.json")
    shutil.copyfile(
        folder / "generation-7/recovery-checkpoint-1.json", work / "origin.json"
    )
    execute(work, check, MODES)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("work", "mesh", "archive"):
        cli.add_argument(k, type=Path)
    args = cli.parse_args()
    run(args.work.resolve(), args.mesh.resolve(), args.archive.resolve())
