"""Probe a compensated restart on the captured tenth linear system only."""

import argparse
import shutil
import subprocess
from pathlib import Path

from compare import require
from experiment import HERE, ROOT, replay
from late_switch import VERSION

DIGEST = "358c5af8af636ca9b2dc20d81a7418a1935dc8c4f310acce306ccfff43664835"


def code():
    orig = subprocess.check_output(
        ["git", "cat-file", "blob", VERSION + ":src/linalg.rs"], cwd=ROOT
    ).decode()
    return (
        compensate(orig)
        + "\n"
        + (HERE / "refine_main.rs.inc").read_text(encoding="utf8")
    ).encode()


def compensate(orig):
    part = (HERE / "refine_restart.rs.inc").read_text(encoding="utf8")
    for src, dst in (
        ("    let mut cycles = 0;", "    let refine = true;\n    let mut cycles = 0;"),
        ("        let beta = norm(&r);", part + "        let beta = norm(&r);"),
        (
            "let next = candidate(&x, &z, &h, &g, j + 1)?;",
            """let next = if refine && cycles >= 3 {
                    let mut delta = candidate(&vec![0.; n], &z, &h, &g, j+1)?;
                    for (v,x0) in delta.iter_mut().zip(&x) { *v += x0; }
                    delta
                } else {
                    candidate(&x, &z, &h, &g, j+1)?
                };""",
        ),
    ):
        require(orig.count(src) == 1, "unexpected source: " + src)
        orig = orig.replace(src, dst)
    return orig


def run(work, source):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.exists()
        and not work.is_relative_to(source),
        "fresh isolated folder",
    )
    matrix = source / "tenth.bin"
    require(replay.sha(matrix) == DIGEST, "not the captured system")
    deps = source / "target/release/deps"
    flags = []
    for lib in ("serde", "thiserror"):
        (path,) = deps.glob("lib" + lib + "-*.rlib")
        flags += ["--extern", lib + "=" + str(path)]
    raw = code()
    work.mkdir()
    shutil.copyfile(matrix, work / "tenth.bin")
    require(replay.sha(work / "tenth.bin") == DIGEST, "matrix copy mismatch")
    (work / "refinement.rs").write_bytes(raw)
    subprocess.run(
        [
            "rustc",
            "--edition=2024",
            "-O",
            "-A",
            "dead_code",
            "-L",
            "dependency=" + str(deps),
            *flags,
            "refinement.rs",
            "-o",
            "refine.exe",
        ],
        cwd=work,
        check=True,
    )
    with (work / "result.txt").open("xb") as f:
        subprocess.run([work / "refine.exe"], cwd=work, stdout=f, check=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("source", type=Path)
    args = cli.parse_args()
    run(args.work.resolve(), args.source.resolve())
