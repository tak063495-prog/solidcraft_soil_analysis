"""Check the load, linear solves, transverse force and native predictor response."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from compare import canonical, events, load, require
from experiment import HERE
from force_curve import TRANSVERSE
from force_gravity import PARENT, TARGET
from force_lab import PROJECTION
from force_native import MODE, check
from force_near_audit import linear
from force_nested import SPAN
from force_session import digest
from late_linear import DIM
from recheck_audit import write

RUNS = {"main": (128, 64, 256), "extra": (112, 96)}


def balanced(row, a):
    value = math.hypot(a["transverse"], a["along_kn"] / row["scale_kn"])
    require(
        a["transverse"] >= 0 and math.isclose(row["force"], value, rel_tol=1e-12),
        "incorrect force decomposition",
    )


def validate(trace, build, points, divisors):
    source, attempt, base, pilot, parent, axis, *body, done, rejected, end = trace
    ref = load(PROJECTION / "summary.json")
    fixed = load(HERE / "force-micro" / "summary.json")["axis"]
    require(
        source["binary"] == build["binary"]
        and source["mode"] == MODE
        and source["parent"] == end["state"] == ref["parent"]
        and source["input"] == ref["input"]
        and source["settings"]["relative_force_tolerance"] == 1e-8
        and source["settings"]["relative_linear_tolerance"] == 1e-10
        and attempt["kind"] == "attempt_started"
        and rejected["kind"] == "rejected"
        and attempt["progress"] == rejected["progress"] == TARGET
        and end["accepted"] is False
        and end["kind"] == "outcome"
        and end["progress"] == PARENT
        and end["reason"]
        == rejected["reason"]
        == "numerical solve failed: native diagnostics complete",
        "different parent",
    )
    require(
        base["data"] == ref["system"]
        and base["id"] == 0
        and pilot["id"] == 1
        and parent["id"] == 2
        and parent["force"] <= 1e-8
        and parent["gravity"] == PARENT
        and all(axis[k] == fixed[k] for k in ("u", "v", "parent_microns"))
        and math.isclose(
            axis["span_m"] * 1e6 + axis["parent_microns"], 40, abs_tol=1e-10
        )
        and tuple(axis["divisors"]) == divisors,
        "different pilot",
    )
    stream = iter(body)
    count = 3
    result = {}
    for d in divisors:
        gravity = PARENT + SPAN / d

        def response(mode, value=None, g=gravity):
            nonlocal count
            a = next(stream) if value is None else value
            require(
                a["kind"] == "response"
                and a["id"] == count
                and a["mode"] == mode
                and a["gravity"] == g
                and a["required"] == 129600
                and a["required_max"] == 1
                and a["used"] == (135855 if mode == 1 else 129600)
                and a["force"] >= 0
                and math.isclose(a["scale_kn"], fixed["norm"] * g, rel_tol=1e-13)
                and (a["trial_zero"] is None or mode == 5),
                "invalid response",
            )
            count += 1
            return a

        held = response(3)
        start = next(stream)
        require(
            held["step"] == parent["step"]
            and held["force"] > 1e-8
            and start["kind"] == "predict"
            and start["id"] == held["id"]
            and start["gravity"] == gravity
            and start["divisor"] == d,
            "wrong prediction",
        )
        step = start["step"]
        last = None
        errors = []
        for k in range(32):
            row = response(4)
            a = next(stream)
            balanced(row, a)
            require(
                a["kind"] == "iterate"
                and a["id"] == row["id"]
                and a["iteration"] == k
                and row["step"] == step
                and (last is None or last == a["transverse"]),
                "changed iterate",
            )
            if not k:
                first = row
            if a["transverse"] <= TRANSVERSE:
                require(a["status"] == "transverse", "unrecognized balance")
                break
            require(a["status"] == "correct", "not a correction")
            linear(a["checks"])
            errors.append(a["checks"][-1]["double_ratio"])
            for j in range(8):
                test = response(3)
                line = next(stream)
                alpha = 2.0**-j
                require(
                    line["kind"] == "line"
                    and line["id"] == test["id"]
                    and line["alpha"] == alpha
                    and 0 <= line["after"] <= test["force"]
                    and line["take"]
                    == (line["after"] < a["transverse"] * (1 - 1e-4 * alpha)),
                    "native line search",
                )
                if line["take"]:
                    step = test["step"]
                    last = line["after"]
                    break
            else:
                raise ValueError("missing step")
        else:
            raise ValueError("no transverse balance")
        stop = next(stream)
        require(
            stop["kind"] == "end"
            and stop["divisor"] == d
            and stop["samples"] == count
            and stop["status"] == "transverse",
            "missing endpoint",
        )
        frozen = response(1)
        trial = row["force"] <= 1e-8
        if trial:
            notice = next(stream)
            require(
                notice["kind"] == "newton"
                and notice["progress"] == gravity
                and notice["newton_iteration"] == 0
                and notice["relative_force_residual"] == row["force"]
                and notice["maximum_material_partitions"] == 1,
                "invalid native trial",
            )
        actual = response(5)
        comparison = next(stream)
        balanced(actual, comparison)
        require(
            actual["step"] == frozen["step"] == row["step"] == digest(points[d])
            and len(points[d]) == 8 * DIM
            and np.linalg.norm(np.frombuffer(points[d], "<f8")) <= 0.01
            and actual["force"] == row["force"]
            and actual["trial_zero"] == (row["force"] if trial else None)
            and comparison["kind"] == "comparison"
            and comparison["native_trial"] == trial
            and comparison["native_id"] == actual["id"]
            and comparison["frozen_id"] == frozen["id"]
            and math.isclose(
                comparison["amplitude_m"], axis["span_m"] / d, abs_tol=1e-13
            )
            and abs(frozen["force"] - actual["force"])
            <= comparison["partition_difference"]
            <= frozen["force"] + actual["force"],
            "different saved point",
        )
        result[str(d)] = {
            "gravity": gravity,
            "held": held["force"],
            "predicted": first["force"],
            "native": actual["force"],
            "step": step,
            "frozen": frozen["force"],
            "corrections": len(errors),
            "max_linear": max(errors),
            "transverse": a["transverse"],
            "trial_zero": trial,
            "delta_m": comparison["delta_m"],
            "amplitude_m": comparison["amplitude_m"],
            "partition_difference": comparison["partition_difference"],
        }
    require(
        next(stream, None) is None
        and done["kind"] == "done"
        and done["count"] == len(divisors)
        and done["samples"] == count <= 512,
        "incomplete evaluation",
    )
    return result


def audit(native, main, extra, output, verify):
    build = check(native)
    require(build == load(native / "build.json"), "different evaluator")
    info = {"committed": PARENT, "full_gravity": False, "points": {}}
    files = {}
    for key, folder in (("main", main), ("extra", extra)):
        trace = events(folder / "native.jsonl")
        points = {d: (folder / f"point-{d}.bin").read_bytes() for d in RUNS[key]}
        info["points"].update(validate(trace, build, points, RUNS[key]))
        files[key + ".jsonl.gz"] = b"".join(canonical(r) + b"\n" for r in trace)
        files.update({f"point-{d}.bin.gz": v for d, v in points.items()})
    files["summary.json"] = (
        json.dumps(info, indent=2, allow_nan=False) + "\n"
    ).encode()
    if not verify:
        output.mkdir()
    for name, raw in files.items():
        write(output / name, raw, verify)
    print([(d, p["native"], p["trial_zero"]) for d, p in info["points"].items()])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("native", "main", "extra", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(args.native, args.main, args.extra, args.output, args.check)
