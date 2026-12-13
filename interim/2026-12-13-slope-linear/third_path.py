"""Replay only the captured third system. Snapshot selected GMRES candidates without returning them."""

import argparse
import shutil
import subprocess
from pathlib import Path

from compare import load, require
from experiment import HERE, ROOT, replay
from wider import VERSION

DIGEST = load(HERE / "rounding-third.json")["matrix_rhs_sha256"]
STEPS = (1500, 1501, 1510, 2000, 2500, 3000)


def source():
    original = subprocess.check_output(
        ["git", "cat-file", "blob", VERSION + ":src/linalg.rs"], cwd=ROOT
    ).decode()
    site = "                sample(iterations, true_residual);"
    require(original.count(site) == 1, "different sampling point")
    snapshot = (
        site
        + """
                if [1500, 1501, 1510, 2000, 2500, 3000].contains(&iterations) {
                    use std::io::Write;
                    let mut out = std::io::BufWriter::new(
                        std::fs::File::create_new(format!("step-{iterations}.bin")).unwrap());
                    for y in &next { out.write_all(&y.to_le_bytes()).unwrap(); }
                    out.flush().unwrap();
                    let mut r = vec![0.; n];
                    compensated_residual(matrix, rhs, &next, &mut r).unwrap();
                    for (i, value) in r.iter_mut().enumerate() {
                        *value *= matrix.values()[matrix.row_ptr()[i]..matrix.row_ptr()[i+1]]
                            .iter().map(|v| v.abs()).fold(0., f64::max);
                    }
                    use std::fs::OpenOptions;
                    let mut log=OpenOptions::new().create(true).append(true).open("ratios.csv").unwrap();
                    writeln!(log,"{iterations},{true_residual},{}",norm(&r)/norm(rhs)).unwrap();
                }"""
    )
    main = (HERE / "refine_main.rs.inc").read_text(encoding="utf8")
    for a, b in (
        ("tenth.bin", "third.bin"),
        (
            "ilut_after_restarts: Some(3),",
            "ilut_after_restarts: Some(3), compensate_after_restarts: Some(3),",
        ),
    ):
        require(main.count(a) == 1, "unexpected driver")
        main = main.replace(a, b)
    return (original.replace(site, snapshot) + "\n" + main).encode()


def run(work, inputs):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.exists()
        and not work.is_relative_to(inputs),
        "fresh directory outside input",
    )
    require(replay.sha(inputs / "third.bin") == DIGEST, "different third system")
    flags = []
    deps = inputs / "target/release/deps"
    for name in ("serde", "thiserror"):
        (lib,) = deps.glob(f"lib{name}-*.rlib")
        flags.extend(["--extern", f"{name}={lib}"])
    code = source()
    work.mkdir()
    (work / "trace.rs").write_bytes(code)
    shutil.copyfile(inputs / "third.bin", work / "third.bin")
    require(replay.sha(work / "third.bin") == DIGEST, "copy changed")
    subprocess.run(
        [
            "rustc",
            "--edition=2024",
            "-O",
            "-A",
            "dead_code",
            "-L",
            f"dependency={deps}",
            *flags,
            "trace.rs",
            "-o",
            "trace.exe",
        ],
        cwd=work,
        check=True,
    )
    require(not (work / "stop").exists(), "stopped before solve")
    with (work / "result.txt").open("xb") as handle:
        subprocess.run([work / "trace.exe"], cwd=work, stdout=handle, check=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("inputs", type=Path)
    args = cli.parse_args()
    run(args.work.resolve(), args.inputs.resolve())
