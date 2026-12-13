"""Search the amplitude at a fixed diagnostic subincrement from the accepted parent."""

import argparse
from pathlib import Path

import numpy as np
from compare import canonical, require
from experiment import ROOT
from force_fraction import parent_step
from force_gravity import PARENT, corrected_force, load_vector
from force_nested import SPAN, basis, refine
from force_session import digest, open_session
from soft_direction import factor


def proposal(points, current, distance=150.0):
    """Predict a nearby amplitude. Reverse at a sign bracket, stop at a turning point."""
    force, stiffness = points[current]
    opposite = [m for m, (f, _) in points.items() if f * force < 0]
    if opposite:
        other = min(opposite, key=lambda x: abs(current - x))
        t = force / (force - points[other][0])
        return current + (other - current) * max(0.05, min(t, 0.95))
    if not stiffness or any(k * stiffness < 0 for _, k in points.values()):
        return None
    return current + max(-distance, min(distance, 1e6 * force / stiffness))


def search(worker, start, load, axes, fraction, log, output):
    ref, v, u = axes
    points = {}
    guess = start
    step = None
    base = axis = None
    for k in range(15):
        m = float(v @ (guess - ref)) * 1e6
        if any(abs(m - a) < 1e-6 for a in points):
            return "repeated_amplitude"
        matrices = []
        status, point = refine(
            worker, guess, fraction, load, axes, m, log, on_balance=matrices.append
        )
        log({"kind": "trial", "microns": m, "fraction": fraction, "status": status})
        if point is None:
            print("unresolved", m, status, flush=True)
            if step is None or abs(step) < 1 or status == "budget":
                return status
            step *= 0.5
            guess = base + step * 1e-6 * axis
            continue
        base, item = point
        (a,) = matrices
        z = factor(a).solve(u)
        stiffness = 1 / float(v @ z)
        axis = z * stiffness
        require(abs(v @ axis - 1) < 1e-12, "changed amplitude scale")
        # The axis is only a seed for a new displacement, never a Newton correction.
        error = float(np.linalg.norm(a @ axis - stiffness * u))
        log(
            {
                "kind": "endpoint",
                "id": item["id"],
                "kn_m": stiffness,
                "seed_error_kn_m": error,
            }
        )
        print(k, m, item["along_kn"], item["ratio"], stiffness, flush=True)
        points[m] = item["along_kn"], stiffness
        if item["ratio"] <= 1e-10:
            base.astype("<f8").tofile(output / "diagnostic.bin")
            log({"kind": "solution", "id": item["id"], "progress": item["progress"]})
            return "diagnostic"
        if error >= 1e-8:
            return "seed_limit"
        target = proposal(points, m)
        if target is None:
            return "turn"
        step = target - m
        guess = base + step * 1e-6 * axis
        if worker.count >= 470:
            return "budget"
    return "outer_limit"


def run(job, layout, lab, seed, curve, output, fraction):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and all(not output.is_relative_to(p) for p in (job, layout, lab, seed, curve)),
        "fresh output folder required",
    )
    require(0 < fraction < 1, "only a diagnostic subincrement")
    load = load_vector(job, layout)
    initial = parent_step(job, layout)
    output.mkdir()
    with (output / "steps.jsonl").open("xb") as stream:

        def log(row):
            stream.write(canonical(row) + b"\n")
            stream.flush()

        with open_session(lab, log) as worker:
            ref, table, v, u = basis(worker, seed, curve)
            _, _, b = worker.sample(initial)
            parent = corrected_force(b, *load, PARENT)[1]
            require(parent <= 1e-8, "parent mismatch")
            log(
                {
                    "kind": "basis",
                    "v": digest(v.tobytes()),
                    "u": digest(u.tobytes()),
                    "load": digest(load[0].tobytes()),
                    "norm": load[1],
                    "parent_ratio": parent,
                    "parent_microns": float(v @ (initial - ref)) * 1e6,
                    "fraction": fraction,
                    "progress": PARENT + fraction * SPAN,
                }
            )
            start = initial * (1 - fraction) + table[40] * fraction
            reason = search(worker, start, load, (ref, v, u), fraction, log, output)
            log({"kind": "done", "reason": reason, "samples": worker.count})
            print(fraction, reason, worker.count, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("job", "layout", "lab", "seed", "curve", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--fraction", type=float, required=True)
    args = parser.parse_args()
    run(
        args.job.resolve(),
        args.layout.resolve(),
        args.lab.resolve(),
        args.seed.resolve(),
        args.curve.resolve(),
        args.output.resolve(),
        args.fraction,
    )
