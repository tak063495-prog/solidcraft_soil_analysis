"""Check whether repeated orthogonal predictions reduce the full nonlinear force."""

import argparse
import json
from pathlib import Path

import numpy as np
from compare import canonical, require
from experiment import ROOT
from force_session import open_session
from late_linear import DIM
from soft_direction import factor, iterate, unit


def projected(a, b):
    lu = factor(a)
    full = lu.solve(b)
    samples, v, u = iterate(a, full, unit(full), decomposition=lu)
    item = samples[-1]
    coeff = float(u @ b)
    rhs = b - u * coeff
    size = np.linalg.norm(rhs)
    norm = np.linalg.norm(b)
    fields = {
        "pair": item,
        "removed_kn": coeff,
        "unmodified_error": float(np.linalg.norm(a @ full - b) / norm),
        "full_norm_m": float(np.linalg.norm(full)),
        "load_fraction": float(size / norm),
    }
    if max(item["left_relative"], item["right_relative"]) > 1e-5:
        return fields | {"status": "unresolved_pair"}, None
    if size <= 1e-12 * norm:
        return fields | {"status": "only_along"}, None
    step = lu.solve(rhs)
    step -= v * (v @ step)
    error = float(np.linalg.norm(a @ step - rhs) / size)
    require(np.isfinite(error), "nonfinite projected residual")
    fields.update(
        norm_m=float(np.linalg.norm(step)),
        projected_error=error,
        original_error=float(np.linalg.norm(a @ step - b) / norm),
    )
    if error > 1e-10:
        return fields | {"status": "projected_limit"}, None
    return fields | {"status": "predictor"}, step


def follow(worker, log, limit=12):
    offset = np.zeros(DIM)
    current = None
    for k in range(limit):
        start, a, b = worker.sample(offset, True)
        require(
            b is not None and (current is None or start["force"] == current),
            "tangent at different point",
        )
        current = start["force"]
        if current <= 1e-8:
            return "check_original", offset, current
        report, step = projected(a, b)
        log({"kind": "projection", "k": k, "id": start["id"], **report})
        print(k, current, report["status"], report.get("original_error"), flush=True)
        if step is None:
            return report["status"], offset, current
        for j in range(15):
            alpha = 2.0**-j
            trial = offset + alpha * step
            if np.linalg.norm(trial) > 0.01:
                continue
            row, _, _ = worker.sample(trial)
            take = row["shortage"] == 0 and row["force"] < current * (1 - 1e-4 * alpha)
            log(
                {
                    "kind": "candidate",
                    "k": k,
                    "id": row["id"],
                    "alpha": alpha,
                    "take": take,
                }
            )
            if take:
                offset = trial
                current = row["force"]
                break
        else:
            return "no_decrease", offset, current
        if current <= 1e-8:
            return "check_original", offset, current
    return "budget", offset, current


def run(folder, output):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.is_relative_to(folder)
        and not output.exists(),
        "fresh result folder",
    )
    output.mkdir()
    with (output / "predictor.jsonl").open("xb") as stream:

        def log(row):
            stream.write(canonical(row) + b"\n")
            stream.flush()

        with open_session(folder, log) as worker:
            reason, step, force = follow(worker, log)
            row, _, _ = worker.sample(step)
            require(row["force"] == force, "nonrepeatable force")
            log(
                {
                    "kind": "diagnostic",
                    "reason": reason,
                    "force": force,
                    "samples": worker.count,
                    "id": row["id"],
                }
            )
    step.astype("<f8").tofile(output / "offset.bin")
    print(json.dumps({"reason": reason, "force": force}))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    run(args.folder.resolve(), args.output.resolve())
