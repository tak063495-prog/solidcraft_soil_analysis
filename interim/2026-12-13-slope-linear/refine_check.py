"""Cross-check the compensated tenth solve against the published failed residuals."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from compare import load, require
from experiment import HERE, replay
from late_linear import assess, read_system
from late_matrix_audit import read_samples
from recheck_audit import write
from refine_restart import DIGEST, code


def check(work, output, verify):
    raw = (work / "tenth.bin").read_bytes()
    require(
        replay.sha(work / "tenth.bin") == DIGEST
        and (work / "refinement.rs").read_bytes() == code(),
        "changed system or solver",
    )
    baseline = HERE / "late-denser-evidence"
    require(
        load(baseline / "summary.json")["matrix_rhs_sha256"] == DIGEST,
        "wrong reference system",
    )
    original = gzip.decompress((baseline / "solve-10.csv.gz").read_bytes())
    trial = (work / "samples.csv").read_bytes()
    first = [line for line in original.splitlines() if int(line.split(b",")[0]) <= 1500]
    other = [line for line in trial.splitlines() if int(line.split(b",")[0]) <= 1500]
    require(
        first == other and first[-1].startswith(b"1500,"),
        "different first three cycles",
    )
    status, n, r = (work / "result.txt").read_text().split()
    require(status in ("ok", "limit"), "unknown return")
    data = read_samples(trial, int(n), float(r), status == "ok")
    data.update(
        matched_samples=len(first),
        matrix_rhs_sha256=DIGEST,
        source_sha256=replay.sha(work / "refinement.rs"),
        program_sha256=replay.sha(work / "refine.exe"),
    )
    if status == "ok":
        a, b = read_system(raw)
        x = np.fromfile(work / "correction.bin", dtype="<f8")
        result, _ = assess(a, b, x)
        require(
            result["double_ratio"] <= 1e-10 and result["within_1e-10"],
            "independent check failed",
        )
        data["control"] = result
    if not verify:
        output.mkdir()
    write(
        output / "summary.json",
        (json.dumps(data, indent=2, allow_nan=False) + "\n").encode(),
        verify,
    )
    write(output / "samples.csv.gz", trial, verify)
    print(data)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    check(args.work, args.output, args.check)
