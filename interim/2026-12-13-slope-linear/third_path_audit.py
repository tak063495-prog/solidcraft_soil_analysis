"""Bind failed GMRES checkpoints to the exact residual of each stored vector."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from compare import load, require
from experiment import HERE, replay
from late_linear import assess, read_system
from late_matrix_audit import read_samples
from recheck_audit import write
from third_path import DIGEST, STEPS, source


def checked_log(raw, ratios, status, reference):
    kind, it, rel = status.split()
    require(
        kind == "limit" and int(it) == 3000 and float(rel) == reference,
        "not the published iteration limit",
    )
    data = read_samples(raw, int(it), float(rel), False)
    samples = {
        int(a): float(b) for a, b in (row.split(b",") for row in raw.splitlines())
    }
    require(ratios.endswith(b"\n"), "truncated ratio")
    rows = []
    for line in ratios.splitlines():
        i, x, y = line.split(b",")
        step, ratio, corrected = int(i), float(x), float(y)
        require(
            samples.get(step) == ratio and 0 <= corrected < math.inf,
            "different measured ratio",
        )
        rows.append((step, ratio, corrected))
    require(tuple(e[0] for e in rows) == STEPS, "unexpected snapshot order")
    return data, rows


def check_vector(a, b, x, measured, compensated):
    require(x.shape == b.shape and np.isfinite(x).all(), "wrong solution size or value")
    control, _ = assess(a, b, x)
    require(
        math.isclose(measured, control["double_ratio"], rel_tol=1e-12),
        "different ordinary CSR residual",
    )
    require(
        control["lower_1e-18"] <= compensated * 1e18 <= control["upper_1e-18"],
        "compensated residual outside integer interval",
    )
    return control


def audit(work, output, verify):
    require(
        (work / "trace.rs").read_bytes() == source()
        and replay.sha(work / "third.bin") == DIGEST
        and not (work / "correction.bin").exists(),
        "changed input, solve or verdict",
    )
    direct = load(HERE / "rounding-third.json")
    ref = load(HERE / "wider-evidence/summary.json")["attempts"][0]
    raw = (work / "samples.csv").read_bytes()
    ratios = (work / "ratios.csv").read_bytes()
    status = (work / "result.txt").read_text(encoding="ascii")
    data, rows = checked_log(raw, ratios, status, float(ref["reason"].split("=")[-1]))
    a, b = read_system((work / "third.bin").read_bytes())
    snapshots = []
    for step, measured, compensated in rows:
        x = np.fromfile(work / f"step-{step}.bin", dtype="<f8")
        control = check_vector(a, b, x, measured, compensated)
        snapshots.append(
            {
                "iteration": step,
                "measured": measured,
                "compensated": compensated,
                "matches_refined_direct": control["solution_sha256"]
                == direct["samples"][2]["solution_sha256"],
                **control,
            }
        )
    result = {
        "matrix_rhs_sha256": DIGEST,
        "source_sha256": replay.sha(work / "trace.rs"),
        "program_sha256": replay.sha(work / "trace.exe"),
        "samples": len(raw.splitlines()),
        **data,
        "snapshots": snapshots,
    }
    if not verify:
        output.mkdir()
    write(
        output / "summary.json",
        (json.dumps(result, indent=2, allow_nan=False) + "\n").encode(),
        verify,
    )
    for name, content in (("samples.csv.gz", raw), ("ratios.csv", ratios)):
        write(output / name, content, verify)
    print(result["samples"], result["min"], result["final"])
    for row in snapshots:
        print(
            row["iteration"],
            row["measured"],
            row["compensated"],
            row["within_1e-10"],
            row["matches_refined_direct"],
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(args.work, args.output, args.check)
