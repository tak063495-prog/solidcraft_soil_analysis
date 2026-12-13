"""Build the development CSR module alone and check the guarded candidate on the original tangent."""

import argparse
import gzip
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
from column_probe import inject
from compare import load, require
from experiment import HERE, ROOT, replay
from late_linear import read_system
from recheck_audit import write
from third_path import DIGEST
from third_path_audit import check_vector

MODULES = ("linalg.rs", "linalg/polish.rs")


def driver():
    src = (HERE / "check_compensated.rs").read_text(encoding="utf8")
    for old, new in (
        ("use soil_fem_3d::linalg::", "mod linalg;\nuse linalg::"),
        ("tenth.bin", "third.bin"),
        (
            "        ..Default::default()",
            "        coordinate_polish: true,\n        ..Default::default()",
        ),
        (
            "    let mut out = BufWriter",
            """    let p=report.coordinate_polish.as_ref().unwrap();
    assert!(p.used && p.iteration==1501);
    assert!(p.trial_residual==report.true_relative_residual);
    serde_json::to_writer(File::create_new("report.json").unwrap(),&report).unwrap();
    let mut out = BufWriter""",
        ),
    ):
        src = inject(src, old, new)
    return src.encode()


def run(work, source):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.exists()
        and not work.is_relative_to(source)
        and replay.sha(source / "third.bin") == DIGEST,
        "fresh folder and original system required",
    )
    deps = source / "target/release/deps"
    opts = []
    for name in ("serde", "serde_json", "thiserror"):
        (lib,) = deps.glob(f"lib{name}-*.rlib")
        opts += ["--extern", f"{name}={lib}"]
    (work / "linalg").mkdir(parents=True)
    for name in MODULES:
        shutil.copyfile(ROOT / "src" / name, work / name)
    (work / "test.rs").write_bytes(driver())
    shutil.copyfile(source / "third.bin", work / "third.bin")
    require(replay.sha(work / "third.bin") == DIGEST, "wrong copied system")
    subprocess.run(
        [
            "rustc",
            "--edition=2024",
            "-O",
            "-A",
            "dead_code",
            "-L",
            f"dependency={deps}",
            *opts,
            "test.rs",
            "-o",
            "test.exe",
        ],
        cwd=work,
        check=True,
    )
    subprocess.run([work / "test.exe"], cwd=work, check=True)


def verify(work):
    require(
        (work / "test.rs").read_bytes() == driver()
        and replay.sha(work / "third.bin") == DIGEST,
        "different test",
    )
    reference = load(HERE / "column-first/summary.json")["interventions"][0]
    raw = gzip.decompress((HERE / "third-evidence/samples.csv.gz").read_bytes())
    expected = [v for v in raw.splitlines() if int(v.split(b",")[0]) <= 1500]
    checks = (work / "samples.csv").read_bytes().splitlines()
    report = load(work / "report.json")
    report.pop("elapsed_seconds")
    proof = report["coordinate_polish"]
    require(
        checks[:-1] == expected
        and checks[-1].split(b",")[0] == b"1501"
        and float(checks[-1].split(b",")[1])
        == report["true_relative_residual"]
        == reference["measured_after"]
        and report["iterations"] == 1501
        and report["restarts"] == 3
        and report["method"] == "csr_gmres_ilu0_then_ilut"
        and proof
        == {
            "iteration": 1501,
            "updates": reference["updates"],
            "original_residual": reference["measured_before"],
            "trial_residual": reference["measured_after"],
            "compensated_before": reference["compensated_before"],
            "compensated_after": reference["compensated_after"],
            "used": True,
        },
        "different checks, decision or report",
    )
    values = np.fromfile(work / "correction.bin", dtype="<f8")
    result = check_vector(
        *read_system((work / "third.bin").read_bytes()),
        values,
        proof["trial_residual"],
        proof["compensated_after"],
    )
    require(result == reference["final"], "solution changed")
    return {
        "sources": {
            name: replay.sha(work / name) for name in (*MODULES, "test.rs", "test.exe")
        },
        "matrix_rhs_sha256": DIGEST,
        "common_checks": len(expected),
        "report": report,
        "exact_control": result,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "source", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    work = args.work.resolve()
    if not args.check:
        run(work, args.source.resolve())
    result = verify(work)
    write(
        args.output,
        (json.dumps(result, indent=2, allow_nan=False) + "\n").encode(),
        args.check,
    )
    print(result["report"]["coordinate_polish"])
