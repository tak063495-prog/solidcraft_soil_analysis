"""Compare capped and original C-01 trials, keeping the recontact load grid fixed."""

import argparse
import json
from pathlib import Path

import numpy as np
from assess import STAGES, Fields
from closed_audit import BASE, stage_verdict
from closed_step import PATHS, study_files
from force_history import interval_trials, split_slip
from force_transfer import (
    GRID,
    GROUND,
    GROUND_SHA,
    HASHES,
    HERE,
    LEVELS,
    MESH,
    MESH_SHA,
    RESULT,
    bundle,
    read,
    read_fields,
    require,
    response,
    sha,
    summarize,
)
from reaction_modes import analyze
from uniform import save

CAPPED = HERE / "closed-step.json"
REPORT = HERE / "closed-comparison.json"


def delta_parts(base, test):
    """Change in squared Y differences, using (new + old) * (new - old)."""
    require(np.array_equal(base["maps"], test["maps"]), "different transfer maps")
    require(np.array_equal(base["first"], test["first"]), "different closure times")
    weight = base["force"] + test["force"]
    change = test["force"] - base["force"]
    # Difference the two increments before taking differences across levels.
    slip = split_slip(base["maps"], weight, test["inc"] - base["inc"])
    ref = (test["ref"] - base["ref"]).sum(axis=(-1, -2))
    residual = test["residual"] - base["residual"]
    target = (weight * change).sum(axis=1)
    anchor = (weight * ref).sum(axis=1)
    free = (weight * residual).sum(axis=1)
    discrepancy = target - (anchor + free + slip.sum(axis=(1, 2)))
    bound = (np.abs(weight) * (base["max_force_kn"] + test["max_force_kn"])).sum(axis=1)
    require(np.all(abs(discrepancy) <= bound + 1e-22), "unexplained Y difference")
    return {
        "total_mn2": (target * 1e12).tolist(),
        "anchor_mn2": (anchor * 1e12).tolist(),
        "free_mn2": (free * 1e12).tolist(),
        "slip_mn2": (slip.sum(axis=(1, 2)) * 1e12).tolist(),
        "unexplained_mn2": (discrepancy * 1e12).tolist(),
        "bound_mn2": (bound * 1e12).tolist(),
    }, slip * 1e12


def compare_fields(before, after):
    out = {}
    for stage in STAGES:
        row = {"smaller": [], "larger": [], "unchanged": [], "discrete": {}}
        for name, entry in before["fields"].items():
            a = entry["by_stage"][stage]
            b = after["fields"][name]["by_stage"][stage]
            if "mismatches" in a:
                row["discrete"][name] = [a["mismatches"], b["mismatches"]]
            else:
                k = "fine_norm"
                group = (
                    "unchanged"
                    if a[k] == b[k]
                    else ("smaller" if b[k] < a[k] else "larger")
                )
                row[group].append(name)
        out[stage] = row
    return out


def measure(places, report, inputs, mesh, op, route):
    require(
        stage_verdict(report) == report["verdict"] and report["verdict"]["complete"],
        "invalid or incomplete study",
    )
    require(report["common_coordinates"] == len(STAGES) * GRID, "incomplete samples")
    data = read_fields(places, route, report, inputs)
    metric = report["fields"]["reaction"]["by_stage"]["recontact"]
    modes = analyze(data["reaction"], data["contact_status"], mesh, metric)
    resp = response(data, op, mesh)
    summary = summarize(resp, modes["top_axis"]["y"])
    trials = np.stack([interval_trials(place / "trace.jsonl") for place in places])
    attempts = []
    for i, n in enumerate(LEVELS):
        entry = report["levels"][str(n)]
        row = entry["stages"][3]
        require(
            row["stage"] == "recontact"
            and row["attempts"] == trials[i].sum()
            and row["accepted"] == trials[i, :, 0].sum(),
            "different trial totals",
        )
        attempts.append([row["attempts"], entry["attempts"]])
    return (
        data,
        resp,
        trials,
        summary,
        {
            "reaction": metric,
            "top_y": modes["top_axis"]["y"],
            "components": summary["all_points"],
            "attempts_recontact_and_total": attempts,
            "passed": report["verdict"]["passed"],
            "exceptions": report["verdict"]["exceptions"],
            "all_passed": report["verdict"]["all_passed"],
            "max_force_kn": resp["max_force_kn"],
        },
    )


def first_changed(a, b):
    require(a.shape == b.shape and a.shape[0] == GRID + 1, "different grids")
    idx = np.flatnonzero((a != b).reshape(GRID + 1, -1).any(axis=1))
    return int(idx[0]) if len(idx) else None


def paired_study(parent, work, trial):
    route = trial.get("route", "original")
    require(route in PATHS, "unknown study route")
    base = BASE if route == "original" else HERE / PATHS[route][0]
    weighted = trial["build"].get("proposal") == "slip-weight-4"
    require(
        sha(base) == HASHES[route] == trial["baseline_sha256"],
        "different baseline",
    )
    require(
        trial["build"] == read(work / "build.json")
        and (route == "original" or weighted),
        "different study build",
    )
    controls, targets = [], []
    for n in LEVELS:
        ref, target, _, _, entry = study_files(
            parent, work, n, route, weighted=weighted
        )
        require(
            entry["input_sha256"]
            == trial["levels"][str(n)]["input_sha256"]
            == sha(target / "input.json"),
            "different paired inputs",
        )
        controls.append(ref)
        targets.append(target)
    return route, read(base), controls, targets


def compare(parent, work, capped=CAPPED):
    after = read(capped)
    route, before, controls, targets = paired_study(parent, work, after)
    require(sha(MESH) == MESH_SHA and sha(GROUND) == GROUND_SHA, "different fixture")
    inputs, mesh = bundle(), read(MESH)
    model = Fields(work, GRID, "native").study.prior
    op = model.operators(
        mesh, read(GROUND), json.loads(inputs[f"{route}-n256.json"]), "cut"
    )
    a, old, trials, ref, previous = measure(controls, before, inputs, mesh, op, route)
    require(ref == read(RESULT)["routes"][route], "different reference")
    b, new, capped_trials, _, current = measure(targets, after, inputs, mesh, op, route)
    fixed = mesh["node_sets"]["top"] + mesh["node_sets"]["bottom"]
    require(
        np.array_equal(a["contact_status"], b["contact_status"]), "different status"
    )
    require(
        np.array_equal(a["u"][:, :, fixed], b["u"][:, :, fixed]), "changed boundary"
    )
    changes = {}
    for i, n in enumerate(LEVELS):
        step = after["levels"][str(n)]["step_check"]
        left = step["first_changed_from"]
        prefix = GRID if left is None else int(GRID * left)
        changes[str(n)] = {key: first_changed(a[key][i], b[key][i]) for key in a}
        require(
            all(x is None or x > prefix for x in changes[str(n)].values())
            and np.array_equal(trials[i, :prefix], capped_trials[i, :prefix]),
            "changed before first different trial",
        )
    parts, slip = delta_parts(old, new)
    begin = int(old["first"].max())
    require(not slip[:, :begin].any(), "slip changed before full contact")
    return {
        "base_sha256": after["baseline_sha256"],
        **({"route": route} if route != "original" else {}),
        "capped_sha256": sha(capped),
        "original": previous,
        "capped": current,
        "first_changed_grid": changes,
        "fine_norm_change": compare_fields(before, after),
        "top_y_change": parts,
        "intervals": [
            {
                "grid": t + 1,
                "original_trials": trials[:, t].tolist(),
                "capped_trials": capped_trials[:, t].tolist(),
                "original_y_mn": (old["force"][:, t] * 1e6).tolist(),
                "capped_y_mn": (new["force"][:, t] * 1e6).tolist(),
                "slip_mn2": slip[:, t].sum(axis=1).tolist(),
            }
            for t in range(begin, GRID)
        ],
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("--capped", type=Path, default=CAPPED)
    cli.add_argument("--output", type=Path, default=REPORT)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report = compare(args.parent, args.work, args.capped)
    if args.check:
        require(report == read(args.output), "different comparison")
    else:
        save(args.output, report)
