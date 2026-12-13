"""Check a smaller diagnostic load from the committed point with frozen partitions."""

import argparse
from pathlib import Path

import ijson
import numpy as np
from compare import canonical, load, require
from experiment import ROOT
from force_gravity import PARENT, TARGET, corrected_force, load_vector
from force_session import open_session, point
from late_linear import DIM, assess
from soft_direction import factor
from step_directions import mapping


def parent_step(job, layout):
    mesh = load(job / "inputs/mesh.json")
    index = tuple(mapping(layout, mesh))
    frozen = np.frombuffer(point(), "<f8", 9963 * 3).reshape(-1, 3)
    with (job / "incomplete.json").open("rb") as f:
        u = np.array(
            next(ijson.items(f, "last_committed.displacement_m", use_float=True))
        )
    full = u - frozen
    step = full[index]
    full[index] = 0
    require(
        np.all(full == 0) and np.linalg.norm(step) < 0.01,
        "wrong boundary or excessive offset",
    )
    return step


def linear(a, r):
    lu = factor(a)
    step = lu.solve(r)
    trials = []
    for k in range(3):
        stats, delta = assess(a, r, step)
        trials.append(stats)
        if stats["within_1e-10"] and stats["double_ratio"] <= 1e-10:
            return step, trials
        if k < 2:
            step = step + lu.solve(delta)
    return None, trials


def search(worker, initial, holding, norm, g, log):
    step = initial.copy()
    current = None
    for k in range(36):
        row, a, b = worker.sample(step, True)
        require(b is not None, "uncovered start")
        r, force = corrected_force(b, holding, norm, g)
        require(current is None or force == current, "nonrepeatable force")
        log(
            {
                "kind": "iterate",
                "k": k,
                "id": row["id"],
                "force": force,
                "progress": g,
                "original_force": row["force"],
            }
        )
        print(k, g * 4096, force, flush=True)
        if force <= 1e-8:
            return "force_only", step
        if k == 35:
            return "iteration_limit", None
        d, checks = linear(a, r)
        log({"kind": "direct", "k": k, "checks": checks, "usable": d is not None})
        if d is None:
            return "linear_limit", None
        for j in range(12):
            alpha = 2.0**-j
            trial = step + alpha * d
            if np.linalg.norm(trial) > 0.01:
                continue
            row, _, value = worker.sample(trial)
            after = (
                None if value is None else corrected_force(value, holding, norm, g)[1]
            )
            take = after is not None and after < force * (1 - 1e-4 * alpha)
            log(
                {
                    "kind": "line",
                    "k": k,
                    "alpha": alpha,
                    "id": row["id"],
                    "force": after,
                    "take": take,
                }
            )
            if take:
                step, current = trial, after
                break
        else:
            return "no_decrease", None
    raise AssertionError("unreachable")


def run(job, layout, folder, output, fraction):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and all(not output.is_relative_to(root) for root in (job, layout, folder)),
        "fresh folder",
    )
    holding, norm = load_vector(job, layout)
    initial = parent_step(job, layout)
    g = PARENT + (TARGET - PARENT) * fraction
    output.mkdir()
    with (output / "fraction.jsonl").open("xb") as stream:

        def log(row):
            stream.write(canonical(row) + b"\n")
            stream.flush()

        with open_session(folder, log) as worker:
            worker.sample(np.zeros(DIM), True)
            row, _, b = worker.sample(initial)
            base = corrected_force(b, holding, norm, PARENT)[1]
            require(base <= 1e-8, "parent force mismatch")
            log({"kind": "parent", "id": row["id"], "force": base})
            reason, x = search(worker, initial, holding, norm, g, log)
            log(
                {
                    "kind": "diagnostic",
                    "progress": g,
                    "reason": reason,
                    "samples": worker.count,
                }
            )
        if x is not None:
            x.astype("<f8").tofile(output / "diagnostic.bin")
    print(reason)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    keys = ("job", "layout", "folder", "output")
    for key in keys:
        cli.add_argument(key, type=Path)
    cli.add_argument(
        "--fraction", type=float, choices=(0.25, 0.5, 0.75, 1.0), required=True
    )
    args = cli.parse_args()
    run(*(getattr(args, k).resolve() for k in keys), args.fraction)
