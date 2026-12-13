"""Replay the candidate at every tested secant multiplier and check state advancement."""

import argparse
import json
from pathlib import Path

import numpy as np
from compare import canonical, events, require
from force_amplitude_audit import inspect_block
from force_follow import MODE, check
from force_follow_path import verify_step
from force_gravity import PARENT
from force_native_path import axes, measures
from force_native_session import session
from force_nested import SPAN
from force_secant_path import predict, resume, schedule
from force_session import digest
from recheck_audit import write


def inspect(trace, points, fine):
    done = trace[-3]
    partial = done["kind"] != "done"
    if partial:
        require(
            fine
            and digest(b"".join(canonical(r) + b"\n" for r in trace))
            == "129b82e0b4e238155aba1d927e7006e7e94b067836398b2bcdc02b7e263ba261",
            "unknown interrupted history",
        )
    responses = [row for row in trace if row["kind"] == "response"]
    require(
        [r["id"] for r in responses]
        == list(range(len(responses) if partial else done["samples"])),
        "incomplete history",
    )
    first = next(i for i, r in enumerate(trace) if r["kind"] == "target")
    end = (
        max(i for i, r in enumerate(trace) if r["kind"] == "result") + 1
        if partial
        else -3
    )
    rows = trace[first:end]
    base = PARENT + SPAN / (48 if fine else 96)
    trials = []
    status = "complete"
    for d, factors in schedule(fine):
        g = PARENT + SPAN / d
        require(
            rows.pop(0) == {"kind": "target", "from": base, "gravity": g, "divisor": d},
            "unexpected target",
        )
        for f in factors:
            if not rows and done["samples"] > 408:
                status = "budget"
                break
            start = rows[0]
            require(
                start["kind"] == "start"
                and start["index"] == len(trials)
                and start["factor"] == f,
                "different prediction",
            )
            i = next(i for i, row in enumerate(rows) if row["kind"] == "measured")
            item = inspect_block(rows[: i + 1], True)
            require(
                all(
                    r["from"] == base
                    and r["gravity"] == g
                    and r["required"] == r["used"] == 129600
                    for r in rows[: i + 1]
                    if r["kind"] == "response"
                ),
                "changed loads",
            )
            rows = rows[i + 1 :]
            index = item["index"]
            require(digest(points[index]) == item["step"], "changed result")
            passed = item["status"] == "transverse" and item["force"] <= 1e-8
            strain = None
            if passed:
                notice, trial = rows[:2]
                rows = rows[2:]
                require(
                    notice["kind"] == "newton"
                    and notice["newton_iteration"] == 0
                    and verify_step(trial, base, g)
                    and trial["step"] == item["step"]
                    and notice["relative_force_residual"]
                    == trial["force"]
                    == item["force"],
                    "unconfirmed advance",
                )
                strain = trial["strain"]
            require(
                rows.pop(0) == {"kind": "result", "index": index, "passed": passed},
                "invalid trial status",
            )
            trials.append(
                item
                | {
                    "from": base,
                    "gravity": g,
                    "divisor": d,
                    "factor": f,
                    "passed": passed,
                    "strain": strain,
                }
            )
            if passed:
                base = g
                break
        else:
            status = "stopped"
        if status != "complete":
            break
    require(
        not rows
        and status == ("stopped" if partial else done["status"])
        and len(trials) == len(points),
        "different termination",
    )
    return {
        "committed": PARENT,
        "temporary_end": base,
        "status": "interrupted_after_completed_trials" if partial else status,
        "fine": fine,
        "trials": trials,
    }


def replay(lab, pilot, curve, seed, prefix, report, points, trace):
    log = []
    with session(lab, log.append, verify=check, mode=MODE) as worker:
        _, _, v, u = axes(worker, pilot, curve)
        left, right, prior, base = resume(worker, seed, prefix)
        require(trace[: len(log)] == log, "different restart")
        for item in report["trials"]:
            g = item["gravity"]
            x = predict(left, right, (g - base) / (base - prior), item["factor"], v)
            candidate = np.frombuffer(points[item["index"]], "<f8")
            require(
                digest(x.tobytes()) == item["initial"]
                and float(v @ (candidate - x)) == item["drift_m"]
                and float(np.linalg.norm(candidate - x)) == item["correction_m"],
                "changed secant",
            )
            row, _, res = worker.sample(candidate, g, 3)
            require(
                row["force"] == item["force"]
                and row["from"] == base == item["from"]
                and measures(res, u, row["scale_kn"])
                == (item["transverse"], item["along_kn"]),
                "different endpoint",
            )
            if item["passed"]:
                trial, _, _ = worker.sample(candidate, g, 5)
                require(
                    verify_step(trial, base, g)
                    and trial["strain"] == item["strain"]
                    and trial["force"] == row["force"],
                    "different material trial",
                )
                prior, base = base, g
                left, right = right, candidate
    require(
        (
            report["status"] == "interrupted_after_completed_trials"
            or trace[-2:] == log[-2:]
        )
        and base == report["temporary_end"],
        "different end state",
    )
    return log


def audit(lab, pilot, curve, resumed, run, output, verify, prefix):
    trace = events(run / "secant.jsonl")
    points = {
        r["index"]: (run / f"point-{r['index']}.bin").read_bytes()
        for r in trace
        if r["kind"] == "measured"
    }
    report = inspect(trace, points, prefix is not None)
    seed = np.fromfile(resumed / "shift--1000.bin", "<f8")
    repeated = replay(lab, pilot, curve, seed, prefix, report, points, trace)
    if not verify:
        output.mkdir()
    for name, data in (("trace", trace), ("replay", repeated)):
        write(
            output / f"{name}.jsonl.gz",
            b"".join(canonical(r) + b"\n" for r in data),
            verify,
        )
    for i, raw in points.items():
        write(output / f"point-{i}.bin.gz", raw, verify)
    write(
        output / "summary.json",
        (json.dumps(report, indent=2, allow_nan=False) + "\n").encode(),
        verify,
    )
    print(report["status"], report["temporary_end"], len(points))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("lab", "pilot", "curve", "resumed", "run", "output"):
        cli.add_argument(name, type=lambda s: Path(s).resolve())
    cli.add_argument("--prefix", type=lambda s: Path(s).resolve())
    cli.add_argument("--check", dest="verify", action="store_true")
    audit(**vars(cli.parse_args()))
