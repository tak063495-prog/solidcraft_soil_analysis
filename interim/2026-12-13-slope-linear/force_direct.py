"""Use a diagnostic secant to predict one intact 4068 -> 4069 gravity increment."""

import argparse
from pathlib import Path

import numpy as np
from compare import canonical, require
from experiment import ROOT
from force_follow import MODE, check
from force_gravity import PARENT, TARGET
from force_mixing import Mixer
from force_native_path import axes, measures, search
from force_native_session import session
from force_session import digest

# The endpoints are only displacement guesses. No material history is transferred.
SHA = (
    "4fde4826ca31d51d452c09a9da2324a38512cab76b6d4905915861a40268cd35",
    "a511c7ceb7c090d87bfe95304e6ae670f934570182d2e3f5ec7d33603ae6c8e2",
)
FACTORS = (1.0, 0.95, 1.05)


def chord(folder):
    x = []
    for i, signature in enumerate(SHA, 3):
        raw = (folder / f"point-{i}.bin").read_bytes()
        require(digest(raw) == signature, "different predictor")
        x.append(np.frombuffer(raw, "<f8"))
    return x


def guess(left, right, factor):
    # (1 - 1/4) / (1/4 - 1/8) = 6
    return right + (6 * factor) * (right - left)


def trial(worker, v, u, history, output, log):
    left, right = chord(history)
    for index, factor in enumerate(FACTORS):
        if worker.count > 405:
            return "budget"
        x = guess(left, right, factor)
        log(
            {
                "kind": "start",
                "index": index,
                "factor": factor,
                "step": digest(x.tobytes()),
            }
        )
        status, candidate = search(worker, x, TARGET, v, u, log, accelerate=Mixer())
        if candidate is None:
            log({"kind": "incomplete", "reason": status})
            return status
        event, _, r = worker.sample(candidate, TARGET, 3)
        require(
            event["from"] == PARENT and event["used"] == event["required"],
            "wrong start",
        )
        transverse, along = measures(r, u, event["scale_kn"])
        raw = candidate.astype("<f8").tobytes()
        with (output / f"point-{index}.bin").open("xb") as f:
            f.write(raw)
        log(
            {
                "kind": "measured",
                "index": index,
                "id": event["id"],
                "step": digest(raw),
                "status": status,
                "force": event["force"],
                "transverse": transverse,
                "along_kn": along,
                "drift_m": float(v @ (candidate - x)),
            }
        )
        print(
            index,
            factor,
            status,
            event["force"],
            transverse,
            along,
            worker.count,
            flush=True,
        )
        if status == "transverse" and event["force"] <= 1e-8:
            return "predictor"
    return "stopped"


def run(lab, pilot, curve, history, output):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and all(not output.is_relative_to(p) for p in (lab, pilot, curve, history)),
        "fresh output",
    )
    output.mkdir()
    with (output / "direct.jsonl").open("xb") as f:

        def log(row):
            f.write(canonical(row) + b"\n")
            f.flush()

        with session(lab, log, verify=check, mode=MODE) as worker:
            _, _, v, u = axes(worker, pilot, curve)
            status = trial(worker, v, u, history, output, log)
            log({"kind": "done", "status": status, "samples": worker.count})


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("lab", "pilot", "curve", "history", "output"):
        cli.add_argument(name, type=lambda s: Path(s).resolve())
    run(**vars(cli.parse_args()))
