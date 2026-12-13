"""Replay the archived predictor and equilibrium points with a fresh Rust evaluator."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from compare import canonical, events, load, require
from force_curve import TRANSVERSE, pilot, transverse
from force_gravity import LEVELS, PARENT, TARGET, corrected_force, load_vector, seeds
from force_lab import PROJECTION, check
from force_session import digest, open_session
from late_linear import DIM
from recheck_audit import write
from soft_direction import factor, iterate, unit


def inspect(trace, reference, build, *, summary_kind="diagnostic"):
    source, attempt, *body, summary, rejected, last = trace
    require(
        source["binary"] == build["binary"]
        and source["parent"] == last["state"] == reference["parent"]
        and source["input"] == reference["input"]
        and last["accepted"] is False
        and source["settings"]["relative_force_tolerance"] == 1e-8
        and source["settings"]["relative_linear_tolerance"] == 1e-10
        and summary["kind"] == summary_kind
        and rejected["kind"] == "rejected"
        and attempt["kind"] == "attempt_started"
        and rejected["progress"] == attempt["progress"] == TARGET
        and last["progress"] == PARENT
        and last["reason"]
        == rejected["reason"]
        == "numerical solve failed: predictor diagnostics complete",
        "changed source or parent",
    )
    responses = [r for r in body if r["kind"] == "response"]
    require(
        len(responses) == summary["samples"]
        and responses[0]["data"] == reference["system"]
        and [r["id"] for r in responses] == list(range(len(responses))),
        "incomplete responses",
    )
    for r in responses:
        require(
            r["scale_kn"] == reference["initial"]["scale_kn"]
            and (
                (r["force"] is None and r["shortage"] > 0 and r["data"] == digest(b""))
                or (
                    r["shortage"] == 0
                    and r["force"] > 1e-8
                    and math.isfinite(r["force"])
                )
            ),
            "inconsistent or newly converged original target",
        )
    return responses


def check_pilot(trace, responses):
    current = responses[0]["force"]
    forces = [current]
    for r in trace:
        if r["kind"] == "projection":
            require(
                r["k"] == len(forces) - 1
                and responses[r["id"]]["force"] == current
                and r["projected_error"] <= 1e-10
                and r["original_error"] > 1e-10,
                "wrong auxiliary solve",
            )
        if r["kind"] == "candidate":
            candidate = responses[r["id"]]["force"]
            take = candidate is not None and candidate < current * (
                1 - 1e-4 * r["alpha"]
            )
            require(take == r["take"], "wrong line decision")
            if take:
                forces.append(candidate)
                current = candidate
    require(
        current == trace[-3]["force"] and trace[-3]["reason"] == "no_decrease",
        "wrong pilot endpoint",
    )
    return forces


def fixed_points(session, trace, table, ref, v, u):
    result = []
    for item in trace:
        if item.get("status") != "balanced_transverse" or item["kind"] != "corrector":
            continue
        m = round(item["h_m"] * 1e6)
        step = table[m]
        row, _, b = session.sample(step)
        require(
            abs(v @ (step - ref) - item["h_m"]) < 1e-13
            and row["force"] == item["force"]
            and float(u @ b) == item["along_kn"]
            and float(np.linalg.norm(transverse(b, u)) / row["scale_kn"])
            == item["transverse"]
            <= TRANSVERSE,
            "unconfirmed transverse point",
        )
        result.append(
            {
                "microns": m,
                **{
                    k: item[k]
                    for k in ("force", "transverse", "along_kn", "stiffness_kn_m")
                },
            }
        )
    require(
        len(table) == len(result) == 11
        and all(row["along_kn"] > 0 for row in result)
        and trace[-3]["reason"] == "no_bracket",
        "changed interval",
    )
    return sorted(result, key=lambda p: p["microns"])


def verify_gravity(session, trace, folder, responses, holding, norm, ref, v):
    (marker,) = (r for r in trace if r["kind"] == "load")
    require(
        marker["norm"] == norm
        and marker["vector"] == digest(holding.tobytes())
        and marker["v"] == digest(v.tobytes()),
        "changed gravity vector",
    )
    rows = []
    for i, item in enumerate(trace):
        if item["kind"] == "gravity" and item["status"] == "correct":
            require(item["error"] <= 1e-10, "inexact bordered step")
        if item["kind"] != "end_point":
            continue
        m = item["microns"]
        require(m in LEVELS, "wrong amplitude")
        if item["status"] == "stopped":
            steps = [
                r for r in trace[:i] if r["kind"] == "gravity" and r["microns"] == m
            ]
            last = steps[-1]
            rows.append(
                {
                    "microns": m,
                    "status": "line_search"
                    if last["status"] == "correct"
                    else last["status"],
                    "steps": len(steps),
                    "error": last.get("error"),
                    "force": last.get("force"),
                }
            )
            continue
        record = trace[i - 1]
        raw = (folder / f"gravity-{m}.bin").read_bytes()
        require(
            record["kind"] == "gravity"
            and item["id"] == record["id"]
            and record["status"] == item["status"] == "balanced"
            and digest(raw) == responses[item["id"]]["step"],
            "wrong gravity point",
        )
        step = np.frombuffer(raw, "<f8")
        sample, _, b = session.sample(step)
        progress = record["progress"]
        _, force = corrected_force(b, holding, norm, progress)
        require(
            abs(v @ (step - ref) - m * 1e-6) < 1e-13
            and sample["force"] == record["original_force"]
            and force == record["force"] <= 1e-10,
            "gravity point mismatch",
        )
        rows.append(
            {
                "microns": m,
                "status": "balanced",
                "steps": record["step"],
                "force": force,
                "progress": progress,
                "units": progress * 4096,
                "original_force": sample["force"],
                "slope": record["slope"],
            }
        )
    require(
        rows and len({r["microns"] for r in rows}) == len(rows),
        "missing or repeated check",
    )
    return rows


def report(job, layout, folder, seed, curve, gravity, follow, output, verify):
    build = check(folder)
    reference = load(PROJECTION / "summary.json")
    ref, expected = pilot(seed)
    table, signature = seeds(curve)
    holding, norm = load_vector(job, layout)
    paths = {
        "pilot": seed / "predictor.jsonl",
        "curve": curve / "curve.jsonl",
        "gravity": gravity / "gravity.jsonl",
        "continuation": follow / "gravity.jsonl",
    }
    traces = {key: events(p) for key, p in paths.items()}
    checked = {key: inspect(rows, reference, build) for key, rows in traces.items()}
    result = {
        "parent": reference["parent"],
        "input": reference["input"],
        "target": TARGET,
        "start": PARENT,
        "accepted": False,
        "pilot": check_pilot(traces["pilot"], checked["pilot"]),
    }
    reference_log = []
    with open_session(folder, reference_log.append) as session:
        session.sample(np.zeros(DIM), True)
        row, a, b = session.sample(ref, True)
        require(row["force"] == expected, "different pilot")
        lu = factor(a)
        x = lu.solve(b)
        _, v, u = iterate(a, x, unit(x), decomposition=lu)
        require(digest(v.tobytes()) == signature, "different mode")
        result["curve"] = fixed_points(session, traces["curve"], table, ref, v, u)
        for key, path in (("gravity", gravity), ("continuation", follow)):
            result[key] = verify_gravity(
                session, traces[key], path, checked[key], holding, norm, ref, v
            )
    traces["repeat"] = reference_log
    if not verify:
        output.mkdir()
    for name, data in (("summary", result), ("build", build)):
        write(
            output / (name + ".json"),
            (json.dumps(data, allow_nan=False, indent=2) + "\n").encode(),
            verify,
        )
    for name, data in traces.items():
        write(
            output / (name + ".jsonl.gz"),
            b"".join(canonical(r) + b"\n" for r in data),
            verify,
        )
    print(result["pilot"])
    print([(r["microns"], r.get("units", r["status"])) for r in result["continuation"]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    keys = ("job", "layout", "folder", "seed", "curve", "gravity", "follow", "output")
    for key in keys:
        parser.add_argument(key, type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    report(*(getattr(args, k).resolve() for k in keys), args.check)
