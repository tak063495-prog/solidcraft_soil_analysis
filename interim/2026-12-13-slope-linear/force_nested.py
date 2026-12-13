"""At fixed displacement amplitude, equilibrate transverse forces before changing gravity."""

import argparse
from itertools import pairwise
from pathlib import Path

import numpy as np
from compare import canonical, require
from experiment import ROOT
from force_curve import TRANSVERSE, constrained, pilot, transverse
from force_gravity import PARENT, TARGET, corrected_force, load_vector, seeds
from force_session import digest, open_session
from late_linear import DIM
from soft_direction import factor, iterate, unit

SPAN = TARGET - PARENT
STOPS = (-100, 0, 40, 100, 200, 400)


def basis(worker, seed, curve):
    ref, expected = pilot(seed)
    table, signature = seeds(curve)
    worker.sample(np.zeros(DIM), True)
    row, a, b = worker.sample(ref, True)
    require(row["force"] == expected, "changed pilot")
    lu = factor(a)
    x = lu.solve(b)
    _, v, u = iterate(a, x, unit(x), decomposition=lu)
    require(digest(v.tobytes()) == signature, "changed direction")
    return ref, table, v, u


def metrics(b, g, u, holding, norm):
    r, force = corrected_force(b, holding, norm, g)
    return r, {
        "ratio": force,
        "along_kn": float(u @ r),
        "transverse": float(np.linalg.norm(transverse(r, u)) / max(g * norm, 1.0)),
    }


def refine(worker, guess, fraction, load, axes, m, log, *, on_balance=None):
    ref, v, u = axes
    g = PARENT + fraction * SPAN
    x = guess
    for k in range(12):
        require(abs(v @ (x - ref) - m * 1e-6) < 1e-13, "amplitude drift")
        if np.linalg.norm(x) > 0.01:
            return "outside", None
        if worker.count >= 500:
            return "budget", None
        row, a, b = worker.sample(x, True)
        item = {
            "kind": "fixed",
            "id": row["id"],
            "microns": m,
            "fraction": fraction,
            "progress": g,
            "step": k,
        }
        if b is None:
            log(item | {"status": "shortage"})
            return "shortage", None
        r, fields = metrics(b, g, u, *load)
        item.update(fields)
        if fields["transverse"] <= TRANSVERSE:
            item["status"] = "transverse"
            log(item)
            if on_balance is not None:
                on_balance(a)
            return "transverse", (x, item)
        d, _, info = constrained(a, r, v, u)
        item["linear_error"] = info["error"]
        if info["error"] > 1e-10 or k == 11:
            status = "linear_limit" if info["error"] > 1e-10 else "iteration_limit"
            log(item | {"status": status})
            return status, None
        log(item | {"status": "correct"})
        for i in range(8):
            alpha = 2.0**-i
            trial = x + d * alpha
            if np.linalg.norm(trial) > 0.01:
                continue
            event, _, btrial = worker.sample(trial)
            after = (
                metrics(btrial, g, u, *load)[1]["transverse"]
                if btrial is not None
                else None
            )
            take = after is not None and after < fields["transverse"] * (
                1 - 1e-4 * alpha
            )
            log(
                {
                    "kind": "line",
                    "id": event["id"],
                    "alpha": alpha,
                    "after": after,
                    "take": take,
                }
            )
            if take:
                x = trial
                break
        else:
            return "no_decrease", None


def next_fraction(points):
    """Use a bracket if available. Otherwise probe halfway, then the parent load."""
    ordered = sorted(points)
    for a, b in pairwise(ordered):
        f, g = points[a][1]["along_kn"], points[b][1]["along_kn"]
        if f * g < 0:
            t = f / (f - g)
            return a + (b - a) * max(0.05, min(0.95, t))
    if 0.5 not in points:
        return 0.5
    if 0.0 not in points:
        return 0.0
    return None


def follow(worker, start, load, axes, m, log, output):
    points = {}
    target = 1.0
    for k in range(14):
        if target is None:
            return "no_bracket"
        if worker.count >= 500:
            return "budget"
        nearest = min(points, key=lambda t: abs(target - t)) if points else None
        guess = points[nearest][0] if nearest is not None else start
        require(target not in points and 0 <= target <= 1, "bad fraction")
        status, point = refine(worker, guess, target, load, axes, m, log)
        log({"kind": "trial", "microns": m, "fraction": target, "status": status})
        print(m, target, status, point and point[1]["along_kn"], flush=True)
        if point is None:
            if nearest is None or abs(nearest - target) < 1 / 128 or status == "budget":
                return status
            target = (target + nearest) / 2
            continue
        x, item = point
        points[target] = point
        if item["ratio"] <= TRANSVERSE:
            x.astype("<f8").tofile(output / f"solution-{m}.bin")
            log(
                {
                    "kind": "solution",
                    "microns": m,
                    "id": item["id"],
                    "progress": item["progress"],
                    "fraction": target,
                }
            )
            return "original" if target == 1 else "diagnostic"
        target = next_fraction(points)
    return "outer_limit"


def run(job, layout, lab, seed, curve, output, amplitudes):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and all(not output.is_relative_to(p) for p in (job, layout, lab, seed, curve)),
        "fresh output folder required",
    )
    require(
        amplitudes
        and len(set(amplitudes)) == len(amplitudes)
        and set(amplitudes) <= set(STOPS),
        "wrong amplitudes",
    )
    load = load_vector(job, layout)
    output.mkdir()
    with (output / "steps.jsonl").open("xb") as stream:

        def log(row):
            stream.write(canonical(row) + b"\n")
            stream.flush()

        with open_session(lab, log) as worker:
            ref, table, v, u = basis(worker, seed, curve)
            log(
                {
                    "kind": "basis",
                    "v": digest(v.tobytes()),
                    "u": digest(u.tobytes()),
                    "load": digest(load[0].tobytes()),
                    "norm": load[1],
                    "amplitudes": amplitudes,
                }
            )
            for m in amplitudes:
                reason = follow(worker, table[m], load, (ref, v, u), m, log, output)
                log(
                    {
                        "kind": "done",
                        "reason": reason,
                        "microns": m,
                        "samples": worker.count,
                    }
                )
                print(m, reason, worker.count, flush=True)
                if reason in ("budget", "original"):
                    break


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("job", "layout", "lab", "seed", "curve", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument(
        "--amplitudes", type=int, nargs="+", choices=STOPS, required=True
    )
    args = parser.parse_args()
    amplitudes = args.amplitudes
    del args.amplitudes
    run(*(p.resolve() for p in vars(args).values()), amplitudes)
