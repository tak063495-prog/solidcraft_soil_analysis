"""Validate delayed ILUT on two independently frozen failed gravity increments."""

import argparse
import shutil
import subprocess
from pathlib import Path

import retained_stall
import stall
from compare import require
from experiment import HERE, ROOT, frozen, replay, sources
from retain import BINARY, execute

VERSION = "0cf2d1a896beb67e9e52e408a5dae979c40d741e"
MODES = {"retained": retained_stall, "previous": stall}


def driver():
    """Preserve every parent check from each original one-increment probe."""
    template = (HERE / "stall_trial.rs").read_text(encoding="utf8")
    signature = "pub fn probe(directory: &Path, mode: &str) -> Result<()> {"
    common = template.split(signature)[0]
    bodies = []
    for mode, code in (
        ("previous", template),
        ("retained", retained_stall.driver().decode()),
    ):
        require(code.startswith(common + signature), "unexpected probe driver")
        body = code[code.index("    let trace = Trace(") :]
        lo = body.index("    options.restart = restart;")
        hi = body.index("    case.validate()?;", lo)
        body = (
            body[:lo]
            + """    assert!(options.ilut_after_restarts.is_none());
    options.restart = 300;
    options.ilut = Some(crate::linalg::IlutOptions {
        drop_tolerance: 0.001, fill_limit: 200,
    });
    options.ilut_after_restarts = Some(3);
    let order = "natural";
"""
            + body[hi:]
        )
        require(
            body.count('directory.join("incomplete.json")') == 1,
            "unexpected input path",
        )
        body = body.replace(
            'directory.join("incomplete.json")',
            'directory.join(format!("{mode}-incomplete.json"))',
        )
        bodies.append(
            f"fn {mode}(directory: &Path, mode: &str) -> Result<()> {{\n" + body
        )
    return (
        common
        + signature
        + """
    match mode {
        "previous" => previous(directory, mode),
        "retained" => retained(directory, mode),
        _ => panic!("unknown mode"),
    }
}
"""
        + "\n".join(bodies)
    ).encode()


def check(work):
    files = sources(work)
    for path, suffix in (
        ("src/linalg.rs", b""),
        ("src/stages.rs", b"\npub mod trial;\n"),
        ("src/mixed_ordering.rs", b""),
    ):
        original = subprocess.check_output(
            ["git", "cat-file", "blob", VERSION + ":" + path], cwd=ROOT
        )
        require(
            (work / path).read_bytes() == original + suffix, "different solver: " + path
        )
    require(
        (work / "src/stages/trial.rs").read_bytes() == driver()
        and replay.sha(work / "mesh.json")
        == retained_stall.REFERENCE["files_sha256"]["mesh.json"]
        and all(
            replay.sha(work / (mode + "-incomplete.json")) == probe.FAILED
            for mode, probe in MODES.items()
        ),
        "changed input or trial",
    )
    return {
        "revision": VERSION,
        "files": files,
        "binary": replay.sha(work / BINARY),
        "inputs": {mode: probe.FAILED for mode, probe in MODES.items()},
    }


def run(work, retained, previous):
    jobs = {"retained": retained, "previous": previous}
    root = (ROOT / "runs").resolve()
    require(
        work.is_relative_to(root)
        and not work.exists()
        and all(not work.is_relative_to(j) for j in jobs.values()),
        "fresh directory in runs",
    )
    for mode, job in jobs.items():
        MODES[mode].validate(job)
    require(
        replay.sha(retained / "inputs/mesh.json")
        == replay.sha(previous / "inputs/mesh.json"),
        "different meshes",
    )
    main = driver()
    frozen(work, VERSION)
    (work / "src/stages/trial.rs").write_bytes(main)
    shutil.copyfile(retained / "inputs/mesh.json", work / "mesh.json")
    for mode, job in jobs.items():
        shutil.copyfile(job / "incomplete.json", work / (mode + "-incomplete.json"))
    execute(work, check, tuple(MODES))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("work", "retained", "previous"):
        cli.add_argument(key, type=Path)
    args = cli.parse_args()
    run(args.work.resolve(), args.retained.resolve(), args.previous.resolve())
