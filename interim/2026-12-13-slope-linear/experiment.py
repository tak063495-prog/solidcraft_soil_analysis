"""Replay one held-out 4,800-element Newton solve, changing only the preconditioner."""

import argparse
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PREVIOUS = HERE.with_name("2026-12-12-griffiths-levels")
sys.path.insert(0, str(PREVIOUS / "trial"))
import replay

REFERENCE = PREVIOUS / "xy2-cutback.json"
MODE = "h9"
OPTION = {"drop_tolerance": 1e-4, "fill_limit": 200}
BASE = "d31b8d65f7c60e623d8eff59c15465bae15e953f"
BEFORE = "ed2087ffbc7c76b01cb15856d3122a398d20c3d3395cff2b92d6f10c49041fd8"
INJECTION = """
    if std::env::var("SC_TEST_ILUT").as_deref() == Ok("yes") {
        assert_eq!(mode, "h9");
        let crate::linalg::LinearSolver::SparseGmresIlu0 { options } =
            &mut case.settings.linear_solver else { panic!("expected GMRES") };
        assert!(options.ilut.is_none());
        options.ilut = Some(crate::linalg::IlutOptions {
            drop_tolerance: 1e-4, fill_limit: 200,
        });
    }
"""


def sources(directory):
    files = [
        directory / "Cargo.toml",
        directory / "Cargo.lock",
        directory / "examples/replay.rs",
        *sorted((directory / "src").rglob("*.rs")),
    ]
    return {p.relative_to(directory).as_posix(): replay.sha(p) for p in files}


def frozen(directory, revision="89a49e89a6e9fa8c076417dc1112470513eb289a"):
    """Rebuild the original probe after production sources have moved on."""
    import io
    import tarfile
    import tempfile

    raw = subprocess.check_output(
        [
            "git",
            "-c",
            "core.autocrlf=false",
            "archive",
            "--format=tar",
            revision,
            "--",
            "Cargo.toml",
            "Cargo.lock",
            "src",
        ],
        cwd=ROOT,
    )
    with tempfile.TemporaryDirectory() as tmp:
        with tarfile.open(fileobj=io.BytesIO(raw), mode="r:") as archive:
            archive.extractall(tmp, filter="data")
        replay.assemble(directory, source=Path(tmp))


def assemble(directory, before=False):
    frozen(directory)
    if before:
        original = subprocess.check_output(
            ["git", "cat-file", "blob", BASE + ":src/linalg.rs"], cwd=ROOT
        )
        target = directory / "src/linalg.rs"
        target.write_bytes(original)
        if replay.sha(target) != BEFORE:
            raise ValueError("unexpected baseline implementation")
    trial = directory / "src/stages/trial.rs"
    code = trial.read_text(encoding="utf8")
    marker = "    case.validate()?;"
    if code.count(marker) != 1:
        raise ValueError("changed trial")
    trial.write_text(
        code.replace(marker, INJECTION + marker), encoding="utf8", newline="\n"
    )


def execute(folder, directory, kinds, before=False):
    replay.inputs(folder, REFERENCE)
    assemble(directory, before)
    run_trials(folder, directory, kinds)


def run_trials(folder, directory, kinds, *, reference=REFERENCE, verify=replay.inputs):
    import os

    originals = sources(directory)
    subprocess.run(
        ["cargo", "build", "--locked", "--offline", "--release", "--example", "replay"],
        cwd=directory,
        check=True,
    )
    binary = (
        directory
        / "target/release/examples"
        / ("replay.exe" if sys.platform == "win32" else "replay")
    )
    digest = replay.sha(binary)
    if sources(directory) != originals:
        raise ValueError("changed sources")
    metadata = {
        "files": originals,
        "binary": digest,
        "parent": replay.sha(reference),
        "plan": kinds,
    }
    (directory / "build.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf8", newline="\n"
    )
    for kind in kinds:
        print("begin", kind, flush=True)
        env = os.environ.copy()
        env["SC_TEST_ILUT"] = {"ilut": "yes", "ilu0": "no"}.get(kind, kind)
        with (directory / (kind + ".jsonl")).open("xb") as output:
            subprocess.run([binary, folder, MODE], stdout=output, check=True, env=env)
        if sources(directory) != originals or replay.sha(binary) != digest:
            raise ValueError("changed binary")
        verify(folder, reference)
        print("end", kind, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("directory", type=Path)
    cli.add_argument("--with-default", action="store_true")
    cli.add_argument(
        "--before",
        action="store_true",
        help="restore the original linalg.rs in the private build",
    )
    args = cli.parse_args()
    execute(
        args.folder.resolve(),
        args.directory.resolve(),
        ["ilut", "ilu0"] if args.with_default else ["ilut"],
        args.before,
    )
