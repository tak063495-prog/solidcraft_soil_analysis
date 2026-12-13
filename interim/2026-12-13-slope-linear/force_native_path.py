"""At near-parent loads, reevaluate partition counts for every predictor and correction."""

import argparse
from pathlib import Path

import numpy as np
from compare import canonical, require
from experiment import ROOT
from force_branch import bordered
from force_curve import TRANSVERSE, pilot, transverse
from force_fraction import parent_step
from force_gravity import PARENT, TARGET, seeds
from force_native_session import session
from force_nested import SPAN
from force_session import digest
from soft_direction import factor, iterate, unit

MAX_STEPS = 32


def axes(worker, seed, curve):
    ref, expected = pilot(seed)
    table, signature = seeds(curve)
    row, a, b = worker.sample(ref, TARGET, 2)
    require(row["force"] == expected, "changed pilot")
    lu = factor(a)
    x = lu.solve(b)
    _, v, u = iterate(a, x, unit(x), decomposition=lu)
    require(digest(v.tobytes()) == signature, "changed direction")
    return ref, table[40], v, u


def measures(b, u, scale):
    return float(np.linalg.norm(transverse(b, u)) / scale), float(u @ b)


def search(worker, x, g, v, u, log, *, accelerate=None):
    amplitude = float(v @ x)
    for k in range(MAX_STEPS):
        if worker.count >= 499:
            return "budget", None
        require(abs(v @ x - amplitude) < 1e-13, "amplitude drift")
        row, a, b = worker.sample(x, g, 4)
        ratio, along = measures(b, u, row["scale_kn"])
        event = {
            "kind": "iterate",
            "id": row["id"],
            "iteration": k,
            "transverse": ratio,
            "along_kn": along,
        }
        if ratio <= TRANSVERSE:
            log(event | {"status": "transverse"})
            return "transverse", x
        if k == MAX_STEPS - 1:
            log(event | {"status": "iteration_limit"})
            return "iteration_limit", x
        correction, checks = bordered(a, b, v, u)
        event["checks"] = checks
        if correction is None:
            log(event | {"status": "linear_limit"})
            return "linear_limit", x
        log(event | {"status": "correct"})
        d, _ = correction
        for j in range(8):
            alpha = 2.0**-j
            trial = x + d * alpha
            require(np.linalg.norm(trial) <= 0.01, "large correction")
            after, _, res = worker.sample(trial, g, 3)
            err, _ = measures(res, u, after["scale_kn"])
            take = bool(err < ratio * (1 - 1e-4 * alpha))
            log(
                {
                    "kind": "line",
                    "id": after["id"],
                    "alpha": alpha,
                    "after": err,
                    "take": take,
                }
            )
            if take:
                if accelerate is not None and err > TRANSVERSE:
                    mixed = accelerate(x, b, trial, res, u)
                    if mixed is not None:
                        require(
                            abs(v @ mixed - amplitude) < 1e-13
                            and np.linalg.norm(mixed) <= 0.01,
                            "invalid extrapolation",
                        )
                        test, _, other = worker.sample(mixed, g, 3)
                        value, _ = measures(other, u, test["scale_kn"])
                        log(
                            {
                                "kind": "mix",
                                "id": test["id"],
                                "after": value,
                                "take": value < err,
                            }
                        )
                        if value < err:
                            trial = mixed
                x = trial
                break
        else:
            return "no_decrease", x
    raise AssertionError("unreachable")


def assess_point(worker, x, g, v, u, initial, log):
    fixed, _, old = worker.sample(x, g, 1)
    fresh, _, new = worker.sample(x, g, 5)
    require(fixed["required"] == fresh["required"], "partition count changed")
    difference = float(np.linalg.norm(old - new) / fresh["scale_kn"])
    for field in (fixed, fresh):
        require(field["scale_kn"] == fresh["scale_kn"], "inconsistent loading")
    err, along = measures(new, u, fresh["scale_kn"])
    entry = {
        "kind": "comparison",
        "frozen_id": fixed["id"],
        "native_id": fresh["id"],
        "transverse": err,
        "along_kn": along,
        "partition_difference": difference,
        "delta_m": float(np.linalg.norm(x - initial)),
        "amplitude_m": float(v @ (x - initial)),
        "native_trial": fresh["trial_zero"] is not None,
    }
    log(entry)
    return entry


def run(job, layout, native, seed, curve, output, divisors):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and all(
            not output.is_relative_to(p) for p in (job, layout, native, seed, curve)
        )
        and divisors
        and len(set(divisors)) == len(divisors)
        and all(16 <= k <= 1024 for k in divisors),
        "fresh folder and distinct diagnostic fractions required",
    )
    initial = parent_step(job, layout)
    output.mkdir()
    with (output / "native.jsonl").open("xb") as stream:

        def log(row):
            stream.write(canonical(row) + b"\n")
            stream.flush()

        with session(native, log) as worker:
            ref, goal, v, u = axes(worker, seed, curve)
            check, _, _ = worker.sample(initial, PARENT, 3)
            require(check["force"] <= 1e-8, "parent mismatch")
            log(
                {
                    "kind": "axis",
                    "v": digest(v.tobytes()),
                    "u": digest(u.tobytes()),
                    "parent_microns": float(v @ (initial - ref)) * 1e6,
                    "span_m": float(v @ (goal - initial)),
                    "divisors": divisors,
                }
            )
            done = 0
            for k in divisors:
                if worker.count > 440:
                    break
                g = PARENT + SPAN / k
                start = initial + (goal - initial) / k
                held, _, _ = worker.sample(initial, g, 3)
                log(
                    {
                        "kind": "predict",
                        "divisor": k,
                        "gravity": g,
                        "id": held["id"],
                        "step": digest(start.astype("<f8").tobytes()),
                    }
                )
                status, x = search(worker, start, g, v, u, log)
                log(
                    {
                        "kind": "end",
                        "divisor": k,
                        "status": status,
                        "samples": worker.count,
                    }
                )
                if x is None:
                    break
                with (output / f"point-{k}.bin").open("xb") as f:
                    f.write(x.astype("<f8").tobytes())
                result = assess_point(worker, x, g, v, u, initial, log)
                print(k, status, result, flush=True)
                done += 1
            log({"kind": "done", "count": done, "samples": worker.count})


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("job", "layout", "native", "seed", "curve", "output"):
        cli.add_argument(name, type=lambda s: Path(s).resolve())
    cli.add_argument("--divisors", type=int, nargs="+", required=True)
    run(**vars(cli.parse_args()))
