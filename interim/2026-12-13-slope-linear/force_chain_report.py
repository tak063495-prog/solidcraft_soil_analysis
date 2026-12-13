"""Replay the saved near-parent states through the native trial entry point."""

import argparse
import gzip
import json
import math
import subprocess
from pathlib import Path

import numpy as np
from compare import canonical, load, require
from experiment import HERE
from force_chain import MODE, check
from force_gravity import PARENT, TARGET
from force_lab import PROJECTION
from force_nested import SPAN
from force_session import digest, point
from late_linear import DIM
from recheck_audit import write
from retain import BINARY
from step_directions import mapping

ORDER = (256, 128, 112, 96, 64)
MATCH = HERE / "native-proportion"


def states(job, layout, points):
    index = tuple(mapping(layout, load(job / "inputs/mesh.json")))
    ref = np.frombuffer(point(), "<f8", 9963 * 3).reshape(-1, 3)
    blocks = []
    for d in ORDER:
        vec = np.frombuffer(points[d], "<f8")
        require(vec.shape == (DIM,) and np.linalg.norm(vec) <= 0.01, "invalid point")
        candidate = ref.copy()
        candidate[index] += vec
        blocks.append(candidate.astype("<f8").tobytes())
    return b"".join(blocks)


def replay(job, layout, chain, points):
    build = check(chain)
    require(
        load(chain / "build.json") == build and not (chain / "stop").exists(),
        "check build and stop",
    )
    payload = states(job, layout, points)
    command = subprocess.run(
        [chain / BINARY, chain, MODE],
        cwd=chain,
        input=payload,
        capture_output=True,
        check=False,
    )
    if command.returncode:
        raise ValueError(command.stderr.decode(errors="replace")[-1500:])
    require(
        command.stdout.endswith(b"\n") and not command.stderr and check(chain) == build,
        "invalid chain output",
    )
    return (
        [json.loads(row) for row in command.stdout.splitlines()],
        build,
        digest(payload),
    )


def inspect(trace, build, ratios):
    source, attempt, *body, rejected, end = trace
    ref = load(PROJECTION / "summary.json")
    require(
        source["mode"] == MODE
        and source["binary"] == build["binary"]
        and source["input"] == ref["input"]
        and source["parent"] == end["state"] == ref["parent"]
        and attempt["kind"] == "attempt_started"
        and attempt["progress"] == rejected["progress"] == TARGET
        and end["accepted"] is False
        and end["progress"] == PARENT
        and end["kind"] == "outcome"
        and rejected["kind"] == "rejected"
        and rejected["reason"]
        == end["reason"]
        == "numerical solve failed: local path checks complete",
        "parent or entry mismatch",
    )
    stream = iter(body)
    out = {}
    for label in ("independent", "sequential"):
        follow = label == "sequential"
        rows = []
        prev = PARENT
        for d in ORDER:
            g = PARENT + SPAN / d
            notification = next(stream)
            trial = notification["kind"] == "newton"
            row = next(stream) if trial else notification
            require(
                row["kind"] == "path_check"
                and row["chain"] == follow
                and row["divisor"] == d
                and row["from"] == prev
                and row["gravity"] == g
                and row["limit"] > 0
                and all(0 <= row[k] < math.inf for k in ("held", "secant", "corrected"))
                and (follow or row["corrected"] == ratios[d]),
                "inconsistent path",
            )
            require(trial == (row["corrected"] <= 1e-8), "missing or excessive trial")
            if trial:
                require(
                    notification["progress"] == g
                    and notification["newton_iteration"] == 0
                    and notification["relative_force_residual"] == row["corrected"]
                    and notification["maximum_material_partitions"] == 1
                    and 0 <= row["strain"]
                    and 0 <= row["plastic_points"] <= 129600
                    and row["local_checks"] == (row["strain"] <= row["limit"]),
                    "invalid iteration or strain",
                )
            else:
                require(
                    all(
                        row[k] is None
                        for k in ("local_checks", "strain", "plastic_points")
                    ),
                    "unverified state",
                )
            rows.append(row)
            if follow:
                if not row["local_checks"]:
                    break
                prev = g
        out[label] = rows
    require(next(stream, None) is None, "excess trial")
    return out


def run(job, layout, chain, output, verify):
    meta = load(MATCH / "summary.json")
    points = {
        d: gzip.decompress((MATCH / f"point-{d}.bin.gz").read_bytes()) for d in ORDER
    }
    require(
        all(digest(raw) == meta["points"][str(d)]["step"] for d, raw in points.items()),
        "changed predictor",
    )
    log, build, sha = replay(job, layout, chain, points)
    ratios = {d: meta["points"][str(d)]["native"] for d in ORDER}
    out = inspect(log, build, ratios)
    out.update(
        payload=sha, committed=PARENT, minimum_increment=SPAN, full_gravity=False
    )
    if not verify:
        output.mkdir()
    write(
        output / "replay.jsonl.gz",
        b"".join(canonical(row) + b"\n" for row in log),
        verify,
    )
    write(
        output / "summary.json",
        (json.dumps(out, indent=2, allow_nan=False) + "\n").encode(),
        verify,
    )
    print([(r["divisor"], r["corrected"]) for r in out["sequential"]])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("job", "layout", "chain", "output"):
        cli.add_argument(name, type=lambda x: Path(x).resolve())
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    run(args.job, args.layout, args.chain, args.output, args.check)
