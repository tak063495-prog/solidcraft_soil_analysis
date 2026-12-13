"""Verify the recorded transverse reductions and distinguish them from full equilibrium."""

import argparse
import gzip
import json
import math
from pathlib import Path

from compare import canonical, events, load, require
from experiment import HERE
from force_curve import TRANSVERSE
from force_gravity import PARENT
from force_lab import PROJECTION, check
from force_nested import SPAN
from force_report import inspect
from recheck_audit import write


def archived(name, kind):
    data = gzip.decompress((HERE / "force-path" / (name + ".jsonl.gz")).read_bytes())
    (entry,) = (
        row for row in map(json.loads, data.splitlines()) if row["kind"] == kind
    )
    return entry


def fixed(item, norm):
    g = item["progress"]
    require(
        0 <= item["fraction"] <= 1 and g == PARENT + item["fraction"] * SPAN,
        "changed load",
    )
    along = item["along_kn"] / max(g * norm, 1.0)
    transverse = item["transverse"]
    require(
        transverse >= 0
        and item["ratio"] > 1e-8
        and math.isclose(math.hypot(along, transverse), item["ratio"], rel_tol=1e-12),
        "force decomposition",
    )
    require(
        (transverse <= TRANSVERSE) == (item["status"] == "transverse"),
        "wrong transverse status",
    )
    if item["status"] != "transverse":
        require(
            item["status"] == ("iteration_limit" if item["step"] == 11 else "correct")
            and 0 <= item["linear_error"] <= 1e-10,
            "invalid linear correction",
        )


def trials(log, records, norm, partial):
    sequence = []
    current = None
    taken = None
    expected = 3 if partial else 2
    for item in log:
        kind = item["kind"]
        if kind in ("line", "fixed"):
            require(
                item["id"] == expected
                and records[expected]["tangent"] == (kind == "fixed"),
                "missing response",
            )
            expected += 1
        if kind == "fixed":
            fixed(item, norm)
            if current is not None:
                require(
                    taken is not None
                    and taken["after"] == item["transverse"]
                    and records[taken["id"]]["step"] == records[item["id"]]["step"]
                    and current["step"] + 1 == item["step"]
                    and all(item[k] == current[k] for k in ("fraction", "microns")),
                    "lost accepted correction",
                )
            else:
                require(item["step"] == 0, "bad initial step")
            current = item
            taken = None
        if kind == "line":
            require(
                current is not None
                and current["status"] == "correct"
                and taken is None
                and item["alpha"] in {2.0**-j for j in range(8)}
                and item["after"] >= 0
                and item["take"]
                == (item["after"] < current["transverse"] * (1 - 1e-4 * item["alpha"])),
                "bad line search",
            )
            if item["take"]:
                taken = item
        if kind == "trial":
            require(
                current
                and current["fraction"] == item["fraction"]
                and current["microns"] == item["microns"],
                "wrong trial",
            )
            if item["status"] == "budget":
                require(taken and expected >= 500, "premature budget")
            else:
                require(
                    current["status"]
                    == item["status"]
                    in {"transverse", "iteration_limit"}
                    and taken is None,
                    "wrong terminal state",
                )
            sequence.append(item | {"last": current})
            current = taken = None
        if kind == "endpoint":
            require(
                partial
                and item["id"] == sequence[-1]["last"]["id"]
                and item["seed_error_kn_m"] < 1e-8
                and math.isfinite(item["kn_m"]),
                "wrong seed",
            )
            sequence[-1]["stiffness_kn_m"] = item["kn_m"]
    require(current is None and expected == len(records), "partial trace")
    return sequence


def summarize(log, build, fraction):
    records = inspect(
        log, load(PROJECTION / "summary.json"), build, summary_kind="done"
    )
    (basis,) = (r for r in log if r["kind"] == "basis")
    axes = archived("curve", "basis")
    load_ref = archived("gravity", "load")
    require(
        basis["v"] == axes["v"]
        and basis["u"] == axes["u"]
        and basis["load"] == load_ref["vector"]
        and basis["norm"] == load_ref["norm"]
        and not any(r["shortage"] for r in records),
        "wrong reference",
    )
    result = trials(log, records, basis["norm"], fraction is not None)
    end = log[-3]
    if fraction is None:
        require(
            basis["amplitudes"] == [40]
            and all(r["microns"] == 40 for r in result)
            and result[-1]["status"] == end["reason"] == "budget"
            and len(records) <= 512,
            "changed amplitude scan",
        )
    else:
        require(
            end["reason"] == "turn"
            and len(result) == 2
            and basis["fraction"] == fraction
            and basis["parent_ratio"] <= 1e-8
            and all(
                r["fraction"] == fraction and r["status"] == "transverse"
                for r in result
            )
            and result[0]["stiffness_kn_m"] * result[1]["stiffness_kn_m"] < 0,
            "changed partial result",
        )
    matches = [r["last"] for r in result if r["status"] == "transverse"]
    require(
        matches and all(r["along_kn"] > 0 for r in matches),
        "sign bracket or no equilibrated points",
    )
    return {
        "reason": end["reason"],
        "samples": len(records),
        "balanced_transverse": len(matches),
        "best_ratio": min(r["ratio"] for r in matches),
        "maximum_correction_error": max(
            r["linear_error"]
            for r in log
            if r["kind"] == "fixed" and r["status"] == "correct"
        ),
        "trials": result,
    }


def audit(lab, scan, quarter, sixteenth, output, verify):
    build = check(lab)
    require(build == load(lab / "build.json"), "changed evaluator")
    reports = {}
    traces = {}
    for name, run, fraction in (
        ("amplitude", scan, None),
        ("quarter", quarter, 0.25),
        ("sixteenth", sixteenth, 0.0625),
    ):
        log = events(run / "steps.jsonl")
        reports[name] = summarize(log, build, fraction)
        traces[name] = b"".join(canonical(r) + b"\n" for r in log)
    if not verify:
        output.mkdir()
    write(
        output / "summary.json",
        (json.dumps(reports, indent=2, allow_nan=False) + "\n").encode(),
        verify,
    )
    for name, trace in traces.items():
        write(output / (name + ".jsonl.gz"), trace, verify)
    print({key: r["best_ratio"] for key, r in reports.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("lab", "scan", "quarter", "sixteenth", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    audit(args.lab, args.scan, args.quarter, args.sixteenth, args.output, args.check)
