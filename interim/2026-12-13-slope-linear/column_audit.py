"""Verify the guarded correction, including independent integer residuals for each intervention."""

import argparse
import json
from itertools import islice
from pathlib import Path

import column_probe
import late_switch
import numpy as np
from compare import canonical, events, load, require
from experiment import HERE, replay
from late_linear import read_system
from late_switch_audit import fields
from recheck_audit import write
from third_path_audit import check_vector
from wider_audit import compare, controls, inputs


def attempted(rows):
    return [
        r
        for r in rows
        if r["kind"] == "linear_solved"
        or (r["kind"] == "rejected" and r["reason"].startswith("GMRES iteration limit"))
    ]


def decision(index, solutions, old, old_a, new, new_a, used, counts):
    require(
        1 <= index <= len(solutions)
        and all(0 <= c <= 19320 for c in counts)
        and len(counts) == 4
        and old > 1e-10
        and used == (new < old and new_a < old_a and max(new, new_a) <= 1e-10),
        "invalid correction decision",
    )
    row = solutions[index - 1]
    report = row["linear_solve"]
    if used:
        require(
            report is not None
            and report["iterations"] == 1501
            and report["restarts"] == 3
            and report["method"] == "csr_gmres_ilu0_then_ilut"
            and report["true_relative_residual"] == new,
            "different selected candidate",
        )
    else:
        require(
            (report is None and row["kind"] == "rejected")
            or (report is not None and 1501 < report["iterations"] <= 3000),
            "unused correction returned",
        )
    return row


def sample(path, matrix, rhs, measured, compensated):
    require(path.stat().st_size == 8 * len(rhs), "wrong vector size")
    return check_vector(
        matrix, rhs, np.fromfile(path, dtype="<f8"), measured, compensated
    )


def review_attempts(work, raw, trace):
    require(raw.endswith(b"\n"), "incomplete intervention")
    solves = attempted(trace)
    records = []
    previous = 0
    for line in raw.splitlines():
        number, x, y, u, v, flag, *steps = line.split(b",")
        idx = int(number)
        counts = list(map(int, steps))
        require(idx > previous and flag in (b"true", b"false"), "intervention sequence")
        previous = idx
        used = flag == b"true"
        old, old_a, new, new_a = map(float, (x, y, u, v))
        row = decision(idx, solves, old, old_a, new, new_a, used, counts)
        filename = work / f"probe-{idx}-system.bin"
        matrix, rhs = read_system(filename.read_bytes())

        initial = sample(work / f"probe-{idx}-initial.bin", matrix, rhs, old, old_a)
        final = sample(work / f"probe-{idx}-final.bin", matrix, rhs, new, new_a)
        if used:
            require(
                final["within_1e-10"]
                and final["double_ratio"] <= 1e-10
                and final["upper_1e-18"] < initial["lower_1e-18"],
                "no certified reduction",
            )
        records.append(
            {
                "solve": idx,
                "target": row["progress"],
                "newton": row["newton_iteration"],
                "used": used,
                "updates": counts,
                "matrix_rhs_sha256": replay.sha(filename),
                "measured_before": old,
                "measured_after": new,
                "compensated_before": old_a,
                "compensated_after": new_a,
                "initial": initial,
                "final": final,
            }
        )
    return records


def review(work, raw, trace):
    records = review_attempts(work, raw, trace)
    first = records[0]
    baseline = load(HERE / "column-early.json")
    require(
        first["solve"] == 3
        and first["used"]
        and first["target"] == 4072 / 4096
        and first["newton"] == 2
        and first["matrix_rhs_sha256"] == baseline["matrix_rhs_sha256"]
        and first["updates"] == [r["changed"] for r in baseline["samples"][1:]]
        and first["initial"]["solution_sha256"]
        == baseline["samples"][0]["solution_sha256"]
        and first["final"]["solution_sha256"]
        == baseline["samples"][-1]["solution_sha256"],
        "first corrected solve differs from independent experiment",
    )
    return records


def audit(job, work, case, output, verify, first):
    late_switch.validate(job)
    build = column_probe.check(work)
    require(build == load(work / "build.json"), "different build")
    original = load(job / "inputs/case.json")["settings"]
    job_id = inputs(case, original)
    old = [e["progress"] for e in events(job / "progress.jsonl")]
    baseline = controls(old) + old[1749:]
    path = work / "coordinates.jsonl"
    log = work / "probes.csv"
    if first:
        with path.open("rb") as f:
            lines = list(islice(f, 8))
        require(
            len(lines) == 8 and all(x.endswith(b"\n") for x in lines),
            "incomplete first solve",
        )
        trace = [json.loads(x) for x in lines]
        with log.open("rb") as f:
            raw = next(f)
        result = compare(
            trace[:7],
            baseline,
            original,
            build["binary"],
            prefix=True,
            coordinates=True,
        )
    else:
        trace = events(path)
        raw = log.read_bytes()
        result = compare(trace, baseline, original, build["binary"], coordinates=True)
        saved = work / "coordinates-fields.json"
        if result["accepted"]:
            result["fields"] = fields(saved, result["state"], end=result["end"])
        else:
            require(not saved.exists(), "rejected trial created fields")
    probes = review(work, raw, trace)
    if not first:
        expected = {
            f"probe-{p['solve']}-{label}.bin"
            for p in probes
            for label in ("system", "initial", "final")
        }
        require(
            {p.name for p in work.glob("probe-*.bin")} == expected,
            "missing intervention records",
        )
    result.update(
        first_only=first,
        managed_case=job_id,
        input=late_switch.FAILED,
        interventions=probes,
    )
    if not verify:
        output.mkdir()
    for label, data in (("build", build), ("summary", result)):
        write(
            output / (label + ".json"),
            (json.dumps(data, indent=2, allow_nan=False) + "\n").encode(),
            verify,
        )
    write(
        output / "trial.jsonl.gz",
        b"".join(canonical(row) + b"\n" for row in trace),
        verify,
    )
    write(output / "probes.csv", raw, verify)
    print(len(probes), sum(p["used"] for p in probes), result.get("end"))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("job", "work", "case", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--first", action="store_true")
    args = cli.parse_args()
    audit(args.job, args.work, args.case, args.output, args.check, args.first)
