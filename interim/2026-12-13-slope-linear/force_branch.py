"""Displacement control from the last accepted Griffiths state (diagnostic only)."""

import argparse
from pathlib import Path

import numpy as np
from compare import canonical, require
from experiment import ROOT
from force_fraction import parent_step
from force_gravity import PARENT, TARGET, corrected_force, load_vector
from force_nested import SPAN, basis
from force_session import digest, open_session
from late_linear import assess
from scipy.sparse import hstack
from soft_direction import factor

# The amplitude coordinate is measured in fractions of the distance from
# the actual parent to the transverse point at 40 microns.
STATIONS = (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64)
FORCE = 1e-10
LINEAR = 1e-10
LIMIT = 16


def bordered(a, r, v, holding):
    """Solve K d + holding dg = r and v^T d = 0 by block elimination.

    Recheck the coupled force equation with exact dot products before
    using an increment, and use those residuals for iterative refinement.
    """
    lu = factor(a)
    z = lu.solve(holding)
    denom = float(v @ z)
    require(np.isfinite(denom) and abs(denom) > 1e-12, "singular amplitude constraint")
    slope = 1 / denom
    joined = hstack((a, holding[:, None]), format="csr")
    d = np.zeros_like(r)
    dg = 0.0
    defect = r
    checks = []
    for _ in range(3):
        load = float(v @ (d + lu.solve(defect))) * slope
        d = d + lu.solve(defect - load * holding)
        extra = float(v @ d) * slope
        dg += load + extra
        d -= extra * z
        entry, defect = assess(joined, r, np.r_[d, dg])
        entry["amplitude_m"] = float(v @ d)
        entry["increment"] = dg
        checks.append(entry)
        if (
            entry["within_1e-10"]
            and entry["double_ratio"] <= LINEAR
            and abs(entry["amplitude_m"]) <= 1e-14
        ):
            return (d, dg), checks
    return None, checks


def inside(x, g):
    return bool(PARENT - SPAN <= g <= TARGET + SPAN and np.linalg.norm(x) <= 0.01)


def correct(worker, guess, initial, axis, load, amplitude, log):
    x, g = guess
    holding, norm = load
    for k in range(LIMIT):
        require(abs(axis @ (x - initial) - amplitude) <= 1e-13, "amplitude drift")
        if not inside(x, g):
            return "outside", None
        if worker.count >= 499:
            return "budget", None
        row, a, b = worker.sample(x, True)
        state = {"kind": "newton", "id": row["id"], "iteration": k, "gravity": g}
        if b is None:
            log(state | {"status": "shortage"})
            return "shortage", None
        r, force = corrected_force(b, holding, norm, g)
        state["ratio"] = force
        if force <= FORCE:
            log(state | {"status": "balanced"})
            return "balanced", (x, g, row["id"], force)
        if k == LIMIT - 1:
            log(state | {"status": "iteration_limit"})
            return "iteration_limit", None
        step, checks = bordered(a, r, axis, holding)
        state["checks"] = checks
        if step is None:
            log(state | {"status": "linear_limit"})
            return "linear_limit", None
        log(state | {"status": "correct"})
        d, dg = step
        for j in range(10):
            alpha = 2.0**-j
            candidate = x + alpha * d
            target = g + alpha * dg
            if not inside(candidate, target):
                log({"kind": "outside", "alpha": alpha, "gravity": target})
                continue
            probe, _, value = worker.sample(candidate)
            trial = (
                None
                if value is None
                else corrected_force(value, holding, norm, target)[1]
            )
            take = trial is not None and trial < force * (1 - 1e-4 * alpha)
            log(
                {
                    "kind": "line",
                    "id": probe["id"],
                    "alpha": alpha,
                    "gravity": target,
                    "ratio": trial,
                    "take": bool(take),
                }
            )
            if take:
                x, g = candidate, target
                break
        else:
            return "no_decrease", None
    raise AssertionError("unreachable")


def predict(points, target):
    # First predictor uses a distant point only to orient the displacement.
    # Subsequently extrapolate the last two balanced observations.
    (i, a, g), (j, b, h) = points[-2:]
    require(i != j, "repeated observation")
    amount = (target - j) / (j - i)
    return b + amount * (b - a), h + amount * (h - g)


def trace(worker, initial, ref, v, seed, load, log, output, divisor):
    span = float(v @ (seed - initial))
    require(0.001 < span < 0.002, "unexpected displacement span")
    event, _, b = worker.sample(initial)
    force = corrected_force(b, *load, PARENT)[1]
    require(force <= 1e-8, "unverified committed state")
    log(
        {
            "kind": "axis",
            "id": event["id"],
            "v": digest(v.tobytes()),
            "load": digest(load[0].tobytes()),
            "norm": load[1],
            "parent_ratio": force,
            "parent_microns": float(v @ (initial - ref)) * 1e6,
            "span_m": span,
            "divisor": divisor,
        }
    )
    points = [(float(divisor), seed, TARGET), (0, initial, PARENT)]
    todo = list(STATIONS)
    while todo:
        station = todo.pop(0)
        if worker.count >= 460:
            return "budget"
        target = station / divisor
        x, g = predict(points, station)
        amplitude = span * target
        log(
            {
                "kind": "predict",
                "station": station,
                "amplitude_m": amplitude,
                "gravity": g,
                "step": digest(x.astype("<f8").tobytes()),
            }
        )
        reason, solution = correct(worker, (x, g), initial, v, load, amplitude, log)
        log(
            {
                "kind": "end",
                "station": station,
                "reason": reason,
                "samples": worker.count,
            }
        )
        if solution is None:
            print(station, reason, worker.count, flush=True)
            if reason == "budget" or station - points[-1][0] <= 1:
                return reason
            middle = (station + points[-1][0]) // 2
            todo[:0] = [middle, station]
            continue
        x, g, idx, ratio = solution
        fraction = (g - PARENT) / SPAN
        points.append((station, x, g))
        with (output / f"point-{station}.bin").open("xb") as f:
            f.write(x.astype("<f8").tobytes())
        log(
            {
                "kind": "saved",
                "station": station,
                "id": idx,
                "gravity": g,
                "fraction": fraction,
                "ratio": ratio,
                "delta_m": float(np.linalg.norm(x - initial)),
            }
        )
        print(station, "balanced", fraction, ratio, worker.count, flush=True)
    return "complete"


def run(job, layout, lab, seed, curve, output, divisor):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and all(not output.is_relative_to(p) for p in (job, layout, lab, seed, curve))
        and divisor in (64, 256, 1024),
        "fresh output folder and known spacing required",
    )
    load = load_vector(job, layout)
    initial = parent_step(job, layout)
    output.mkdir()
    with (output / "branch.jsonl").open("xb") as stream:

        def log(row):
            stream.write(canonical(row) + b"\n")
            stream.flush()

        with open_session(lab, log) as worker:
            ref, table, v, _ = basis(worker, seed, curve)
            reason = trace(
                worker, initial, ref, v, table[40], load, log, output, divisor
            )
            log({"kind": "done", "reason": reason, "samples": worker.count})
            print(reason, worker.count, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("job", "layout", "lab", "seed", "curve", "output"):
        cli.add_argument(name, type=lambda s: Path(s).resolve())
    cli.add_argument("--divisor", type=int, default=64)
    run(**vars(cli.parse_args()))
