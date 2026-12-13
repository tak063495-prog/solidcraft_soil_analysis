"""Audit the short displacement-control and frozen-partition trials from the same parent."""

import argparse
import json
import math
from pathlib import Path

from compare import canonical, events, load, require
from force_branch import FORCE, LINEAR
from force_curve import TRANSVERSE
from force_gravity import PARENT
from force_lab import PROJECTION, check
from force_micro import DIVISORS
from force_nested import SPAN
from force_nested_audit import archived
from force_report import inspect
from recheck_audit import write


def linear(checks):
    require(1 <= len(checks) <= 3, "missing linear check")
    for i, row in enumerate(checks):
        a, b = row["lower_1e-18"], row["upper_1e-18"]
        require(
            0 <= a <= b <= a + 1
            and row["within_1e-10"] == (b <= 10**8)
            and 0 <= row["double_ratio"] < math.inf,
            "contradictory linear bounds",
        )
        valid = (
            b <= 10**8
            and row["double_ratio"] <= LINEAR
            and abs(row["amplitude_m"]) <= 1e-14
        )
        require(valid == (i + 1 == len(checks)), "invalid correction")
    return checks[-1]["increment"]


def parse(trace, build):
    matches = inspect(
        trace, load(PROJECTION / "summary.json"), build, summary_kind="done"
    )
    axis = trace[5]
    require(
        trace[2:5] == matches[:3]
        and axis["kind"] == "axis"
        and 0 <= axis["parent_ratio"] <= 1e-8
        and axis["norm"] > 0,
        "wrong parent",
    )
    return axis, matches, iter(trace[6:-3])


def sample(stream, records, idx, tangent):
    row = next(stream)
    require(
        row == records[idx] and row["tangent"] == tangent and row["shortage"] == 0,
        "response order",
    )
    item = next(stream)
    require(item["id"] == idx, "displaced query")
    return row, item


def branch(trace, build, divisor):
    axis, records, stream = parse(trace, build)
    predict = next(stream)
    start = PARENT + SPAN / divisor
    require(
        axis["divisor"] == divisor
        and axis["id"] == 2
        and predict["kind"] == "predict"
        and predict["station"] == 1
        and predict["amplitude_m"] == axis["span_m"] / divisor
        and predict["gravity"] == start,
        "wrong first station",
    )
    x = predict["step"]
    g = start
    last = None
    idx = 3
    for k in range(16):
        row, a = sample(stream, records, idx, True)
        idx += 1
        require(
            row["step"] == x
            and a["iteration"] == k
            and a["kind"] == "newton"
            and a["gravity"] == g
            and a["ratio"] > FORCE
            and (last is None or a["ratio"] == last)
            and a["status"] == "correct",
            "invalid displacement iteration",
        )
        dg = linear(a["checks"])
        for j in range(10):
            probe, test = sample(stream, records, idx, False)
            idx += 1
            alpha = 2.0**-j
            target = g + alpha * dg
            require(
                test["kind"] == "line"
                and test["alpha"] == alpha
                and test["gravity"] == target
                and 0 <= test["ratio"] < math.inf
                and test["take"] == (test["ratio"] < a["ratio"] * (1 - 1e-4 * alpha)),
                "displacement line search",
            )
            if test["take"]:
                x, g, last = probe["step"], target, test["ratio"]
                break
        else:
            break
    end = next(stream)
    require(
        next(stream, None) is None
        and idx == end["samples"] == len(records)
        and end["station"] == 1
        and end["kind"] == "end"
        and not test["take"]
        and j == 9
        and end["reason"] == trace[-3]["reason"] == "no_decrease",
        "wrong termination",
    )
    return axis, {
        "divisor": divisor,
        "step": predict["step"],
        "reason": end["reason"],
        "samples": idx,
        "initial_ratio": trace[8]["ratio"],
        "last_ratio": a["ratio"],
        "last_fraction": (g - PARENT) / SPAN,
        "amplitude_m": predict["amplitude_m"],
    }


def fixed(trace, build):
    axis, records, stream = parse(trace, build)
    require(axis["parent_id"] == 2, "wrong parent sample")
    summary = []
    idx = 3
    for divisor in DIVISORS:
        predict = next(stream)
        g = PARENT + SPAN / divisor
        require(
            predict["kind"] == "predict"
            and predict["divisor"] == divisor
            and predict["gravity"] == g
            and predict["at_parent"] > 1e-8,
            "bad frozen prediction",
        )
        x = predict["step"]
        last = None
        for k in range(12):
            row, a = sample(stream, records, idx, True)
            idx += 1
            force = math.hypot(a["transverse"], a["along_kn"] / (g * axis["norm"]))
            require(
                row["step"] == x
                and a["kind"] == "fixed"
                and a["step"] == k
                and a["microns"] == predict["microns"]
                and a["progress"] == g
                and a["fraction"] == 1 / divisor
                and a["transverse"] > TRANSVERSE
                and (last is None or last == a["transverse"])
                and math.isclose(force, a["ratio"], rel_tol=1e-12)
                and 0 <= a["linear_error"] <= LINEAR
                and a["status"] == ("iteration_limit" if k == 11 else "correct"),
                "invalid transverse iteration",
            )
            if k == 0:
                initial = a["ratio"]
            if k == 11:
                break
            for j in range(8):
                probe, test = sample(stream, records, idx, False)
                idx += 1
                alpha = 2.0**-j
                require(
                    test["kind"] == "line"
                    and test["alpha"] == alpha
                    and test["after"] >= 0
                    and test["take"]
                    == (test["after"] < a["transverse"] * (1 - 1e-4 * alpha)),
                    "transverse line search",
                )
                if test["take"]:
                    x, last = probe["step"], test["after"]
                    break
            else:
                raise ValueError("unexplained frozen correction")
        end = next(stream)
        require(
            end["kind"] == "end"
            and end["divisor"] == divisor
            and end["reason"] == "iteration_limit"
            and end["samples"] == idx,
            "bad transverse end",
        )
        summary.append(
            {
                "divisor": divisor,
                "step": predict["step"],
                "at_parent": predict["at_parent"],
                "initial_ratio": initial,
                "last_ratio": a["ratio"],
                "transverse": a["transverse"],
                "reason": end["reason"],
            }
        )
    require(
        idx == len(records)
        and trace[-3]["count"] == len(summary)
        and next(stream, None) is None,
        "missing or extra trial",
    )
    return axis, summary


def summarize(logs, build):
    controls = archived("gravity", "load")
    axis, rows = fixed(logs["micro"], build)
    require(
        axis["load"] == controls["vector"]
        and axis["v"] == controls["v"]
        and axis["norm"] == controls["norm"],
        "changed load or axis",
    )
    pairs = []
    for d in (64, 256):
        other, result = branch(logs[str(d)], build, d)
        previous = next(r for r in rows if r["divisor"] == d)
        require(
            all(
                axis[k] == other[k]
                for k in ("load", "norm", "parent_microns", "parent_ratio", "v")
            )
            and result["step"] == previous["step"]
            and result["initial_ratio"] == previous["initial_ratio"],
            "different starting point",
        )
        pairs.append(result)
    return {
        "axis": axis,
        "controls": pairs,
        "fixed": rows,
        "committed_progress": PARENT,
        "full_gravity": False,
    }


def audit(lab, large, small, micro, output, verify):
    build = check(lab)
    require(build == load(lab / "build.json"), "bad evaluator")
    logs = {
        "64": events(large / "branch.jsonl"),
        "256": events(small / "branch.jsonl"),
        "micro": events(micro / "micro.jsonl"),
    }
    summary = summarize(logs, build)
    if not verify:
        output.mkdir()
    for key, log in logs.items():
        write(
            output / (key + ".jsonl.gz"),
            b"".join(canonical(r) + b"\n" for r in log),
            verify,
        )
    write(
        output / "summary.json",
        (json.dumps(summary, indent=2, allow_nan=False) + "\n").encode(),
        verify,
    )
    print([r["last_ratio"] for r in summary["fixed"]])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("lab", "large", "small", "micro", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(args.lab, args.large, args.small, args.micro, args.output, args.check)
