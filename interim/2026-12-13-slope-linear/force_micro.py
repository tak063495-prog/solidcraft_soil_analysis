"""Hold the load and projected displacement at proportional values near the parent."""

import argparse
from pathlib import Path

import numpy as np
from compare import canonical, require
from experiment import ROOT
from force_fraction import parent_step
from force_gravity import PARENT, corrected_force, load_vector
from force_nested import SPAN, basis, refine
from force_session import digest, open_session

DIVISORS = (64, 128, 256, 512, 1024)


def scan(worker, initial, load, axes, seed, output, log):
    ref, v, u = axes
    row, _, b = worker.sample(initial)
    force = corrected_force(b, *load, PARENT)[1]
    require(force <= 1e-8, "parent mismatch")
    log(
        {
            "kind": "axis",
            "v": digest(v.tobytes()),
            "u": digest(u.tobytes()),
            "load": digest(load[0].tobytes()),
            "norm": load[1],
            "parent_ratio": force,
            "parent_microns": float(v @ (initial - ref)) * 1e6,
            "parent_id": row["id"],
        }
    )
    done = 0
    for divisor in DIVISORS:
        if worker.count >= 450:
            break
        fraction = 1 / divisor
        x = initial + fraction * (seed - initial)
        m = float(v @ (x - ref)) * 1e6
        g = PARENT + SPAN * fraction
        held = corrected_force(b, *load, g)[1]
        log(
            {
                "kind": "predict",
                "divisor": divisor,
                "gravity": g,
                "at_parent": held,
                "microns": m,
                "step": digest(x.astype("<f8").tobytes()),
            }
        )
        status, point = refine(worker, x, fraction, load, axes, m, log)
        event = {
            "kind": "end",
            "divisor": divisor,
            "samples": worker.count,
            "reason": status,
        }
        if point is not None:
            step, item = point
            with (output / f"point-{divisor}.bin").open("xb") as f:
                f.write(step.astype("<f8").tobytes())
            event.update(
                id=item["id"],
                ratio=item["ratio"],
                delta_m=float(np.linalg.norm(step - initial)),
                full_force_within=bool(item["ratio"] <= 1e-8),
            )
        log(event)
        done += 1
        print(event, flush=True)
    log({"kind": "done", "count": done, "samples": worker.count})


def run(job, layout, lab, seed, curve, output):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and all(not output.is_relative_to(p) for p in (job, layout, lab, seed, curve)),
        "fresh folder",
    )
    load = load_vector(job, layout)
    initial = parent_step(job, layout)
    output.mkdir()
    with (output / "micro.jsonl").open("xb") as stream:

        def log(row):
            stream.write(canonical(row) + b"\n")
            stream.flush()

        with open_session(lab, log) as worker:
            ref, table, v, u = basis(worker, seed, curve)
            scan(worker, initial, load, (ref, v, u), table[40], output, log)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("job", "layout", "lab", "seed", "curve", "output"):
        cli.add_argument(name, type=lambda s: Path(s).resolve())
    run(**vars(cli.parse_args()))
