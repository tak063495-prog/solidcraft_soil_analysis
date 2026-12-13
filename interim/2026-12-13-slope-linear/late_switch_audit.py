"""Validate the 4068 -> 4069 matched prefix and the original linear budget."""

import argparse
import copy
import json
import re
from pathlib import Path

import late_switch as trial
import numpy as np
from compare import canonical, events, load, require
from recheck_audit import write
from retain_audit import normalized, summarize
from span_fields import GLOBAL, MATERIAL, RETURNS, state

PARENT = "563d09195c89f07ba310c6e88f622177655d4362c0e57df51742a12eb75b6833"
START = 4068 / 4096
TARGET = 4069 / 4096
ORIGINAL = [626, 527, 536, 843, 854, 1001, 1001, 1001, 1001]


def verified_settings(settings, denser=False):
    opts = settings["linear_solver"]["options"]
    require(
        settings["linear_solver"]["method"] == "sparse_gmres_ilu0"
        and opts
        == {"restart": 500, "pivot_tolerance": 1e-14, "maximum_iterations": 3000}
        and settings["minimum_increment"] == 1 / 4096
        and settings["maximum_newton_iterations"] == 35
        and settings["relative_force_tolerance"] == 1e-8
        and settings["relative_linear_tolerance"] == 1e-10
        and settings["tangent_perturbation"] == 1e-9
        and settings["material_maximum_substep"] == 1e-4
        and all(
            settings[k] is True
            for k in (
                "geostatic_recheck_step",
                "geostatic_retain_iterate",
                "geostatic_secant",
            )
        ),
        "different settings",
    )
    result = copy.deepcopy(settings)
    result["linear_solver"]["options"].update(
        ilut={
            "drop_tolerance": 0.0001 if denser else 0.001,
            "fill_limit": 400 if denser else 200,
        },
        ilut_after_restarts=3,
    )
    return result


def attempt(body, target):
    solves = []
    clean = []
    for row in body:
        require(
            row["stage_index"] == 0
            and row["stage"] == "geostatic_equilibration"
            and row["progress"] == target,
            "unexpected stage or target",
        )
        if row["kind"] == "linear_solved":
            info = row["linear_solve"]
            n = info["iterations"]
            require(
                type(n) is int
                and 0 < n <= 3000
                and info["dimension"] == 19320
                and info["stored_nonzeros"] == 861944
                and info["restarts"] == (n - 1) // 500
                and info["method"]
                == ("csr_gmres_ilu0_then_ilut" if n > 1500 else "csr_gmres_ilu0")
                and 0 <= info["true_relative_residual"] <= 1e-10
                and row["newton_iteration"] == len(solves),
                "unexpected linear solve",
            )
            solves.append(info)
            row = row | {"linear_solve": info | {"method": "csr_gmres_ilu0"}}
        clean.append(row)
    summary, last = summarize(clean, START)
    require(len(summary) == 1 and summary[0]["target"] == target, "wrong increment")
    return summary[0], last, solves


def compare(trace, original, settings, binary, *, denser=False):
    src, *body, outcome = trace
    require(
        src
        == {
            "kind": "source",
            "input": trial.FAILED,
            "mode": "r500_denser" if denser else trial.MODE,
            "parent": PARENT,
            "binary": binary,
            "ordering": "natural",
            "settings": verified_settings(settings, denser),
        },
        "different input, state or settings",
    )
    require(
        len(original) == 21
        and original[-1]["kind"] == "rejected"
        and original[-1]["reason"] == trial.LAST
        and [e["linear_solve"]["iterations"] for e in original if e["linear_solve"]]
        == ORIGINAL
        and [normalized(e) for e in original[:-1]]
        == [normalized(e) for e in body[:20]],
        "different pre-switch progress",
    )
    result, last, solves = attempt(body, TARGET)
    accepted = result["verdict"] == "ok"
    require(
        outcome["kind"] == "outcome"
        and outcome["accepted"] is accepted
        and body[-1]["kind"] == ("accepted" if accepted else "rejected")
        and outcome["progress"] == last
        and outcome["reason"] == body[-1]["reason"]
        and outcome["newton"] == body[-1]["newton_iteration"]
        and outcome["force"] == body[-1]["relative_force_residual"]
        and result["newton"] <= 35,
        "different terminal status",
    )
    if accepted:
        require(
            outcome["state"] != PARENT
            and re.fullmatch("[0-9a-f]{64}", outcome["state"])
            and outcome["newton"] == result["newton"] == len(solves)
            and 0 <= outcome["force"] == result["force"] <= 1e-8
            and last == TARGET,
            "invalid acceptance",
        )
    else:
        require(outcome["state"] == PARENT and last == START, "rejection changed state")
    return {
        **result,
        "parent": PARENT,
        "state": outcome["state"],
        "input": trial.FAILED,
        "original_reason": trial.LAST,
        "original_trace": trial.STREAM,
        "terminal_reason": outcome["reason"],
        "matched_events": 20,
        "iterations": [x["iterations"] for x in solves],
        "switched_at_newton": [
            i for i, x in enumerate(solves) if x["iterations"] > 1500
        ],
    }


def fields(path, sha, *, end=TARGET):
    saved = state(path, sha, end=end)
    for name, shape in GLOBAL.items():
        a = np.asarray(saved[name])
        require(a.shape == shape and np.isfinite(a).all(), "invalid nodal data")
    points = saved["material_states"]
    for name, shape in MATERIAL.items():
        a = np.asarray([x[name] for x in points])
        require(a.shape == shape and np.isfinite(a).all(), "invalid material state")
    require(all(x["last_return"] in RETURNS for x in points), "unknown return")
    disp = np.linalg.norm(saved["displacement_m"], axis=1)
    peak = max(range(len(points)), key=lambda i: points[i]["equivalent_plastic_strain"])
    return {
        "nodes": len(disp),
        "peak_displacement_mm": float(disp.max() * 1000),
        "node": int(disp.argmax()),
        "points": len(points),
        "peak_equivalent": points[peak]["equivalent_plastic_strain"],
        "point": peak,
    }


def audit(job, work, output, verify):
    trial.validate(job)
    build = trial.check(work)
    require(build == load(work / "build.json"), "changed build")
    settings = load(job / "inputs/case.json")["settings"]
    original = [e["progress"] for e in events(job / "progress.jsonl")[-21:]]
    trace = events(work / (trial.MODE + ".jsonl"))
    result = compare(trace, original, settings, build["binary"])
    saved = work / (trial.MODE + "-fields.json")
    if result["verdict"] == "ok":
        result["fields"] = fields(saved, result["state"])
    else:
        require(not saved.exists(), "fields from rejected attempt")
    if not verify:
        output.mkdir()
    for name, data in (("build", build), ("summary", result), ("settings", settings)):
        write(
            output / (name + ".json"),
            (json.dumps(data, indent=2, allow_nan=False) + "\n").encode(),
            verify,
        )
    for name, data in (("original", original), ("switch", trace)):
        write(
            output / (name + ".jsonl.gz"),
            b"".join(canonical(e) + b"\n" for e in data),
            verify,
        )
    print(result)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("job", "work", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(args.job, args.work, args.output, args.check)
