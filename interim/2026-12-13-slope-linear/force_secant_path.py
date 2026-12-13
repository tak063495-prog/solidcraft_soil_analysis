"""Advance only temporary states using the last successful displacement secant."""

import argparse
from pathlib import Path

import numpy as np
from compare import canonical, events, require
from experiment import ROOT
from force_amplitude import BASE, GOAL, restore
from force_follow import MODE, check
from force_follow_path import verify_step
from force_gravity import PARENT
from force_mixing import Mixer
from force_native_path import axes, measures, search
from force_native_session import session
from force_nested import SPAN
from force_session import digest

ORDER = (80, 64, 48, 32, 16)
FACTORS = (1.0, 0.75, 1.25, 0.5, 1.5)
FINE = (0.995, 1.005, 0.98, 1.02, 0.95)
SEED = "57a182f94a11c9a00b79311203a484328ab677402de89f525404f5d3596a1270"


def start(worker, seed):
    left, _ = restore(worker)
    require(digest(seed.tobytes()) == SEED, "incorrect replacement")
    result, _, _ = worker.sample(seed, GOAL, 5)
    require(verify_step(result, BASE, GOAL), "unverified replacement")
    return left


def predict(left, right, span, ratio, v):
    require(
        span > 0 and ratio in FACTORS + FINE and v @ (right - left) > 0, "bad secant"
    )
    return right + (right - left) * (span * ratio)


def step(worker, v, u, x, g, base, log, index, factor, out):
    log(
        {"kind": "start", "step": digest(x.tobytes()), "factor": factor, "index": index}
    )
    status, candidate = search(worker, x, g, v, u, log, accelerate=Mixer())
    require(candidate is not None, "incomplete search")
    event, _, residual = worker.sample(candidate, g, 3)
    transverse, along = measures(residual, u, event["scale_kn"])
    require(event["from"] == base and event["used"] == 129600, "changed history")
    raw = candidate.astype("<f8").tobytes()
    with (out / f"point-{index}.bin").open("xb") as f:
        f.write(raw)
    log(
        {
            "kind": "measured",
            "id": event["id"],
            "index": index,
            "status": status,
            "step": digest(raw),
            "force": event["force"],
            "transverse": transverse,
            "along_kn": along,
            "correction_m": float(np.linalg.norm(candidate - x)),
            "drift_m": float(v @ (candidate - x)),
        }
    )
    passed = False
    if status == "transverse" and event["force"] <= 1e-8:
        trial, _, _ = worker.sample(candidate, g, 5)
        passed = verify_step(trial, base, g)
        require(passed and trial["force"] == event["force"], "native mismatch")
    log({"kind": "result", "index": index, "passed": passed})
    print(
        index,
        factor,
        status,
        event["force"],
        transverse,
        passed,
        worker.count,
        flush=True,
    )
    return candidate if passed else None


def resume(worker, seed, prefix):
    left = start(worker, seed)
    right = seed
    prior, base = BASE, GOAL
    if prefix:
        rows = events(prefix / "secant.jsonl")
        accepted = [r["index"] for r in rows if r["kind"] == "result" and r["passed"]]
        require(
            rows[-3]["status"] == "stopped" and accepted == [0, 1, 2], "wrong prefix"
        )
        for i, d in enumerate(ORDER[:3]):
            nxt = np.fromfile(prefix / f"point-{i}.bin", "<f8")
            item = next(r for r in rows if r["kind"] == "measured" and r["index"] == i)
            require(digest(nxt.tobytes()) == item["step"], "changed prior step")
            target = PARENT + SPAN / d
            row, _, _ = worker.sample(nxt, target, 5)
            require(
                verify_step(row, base, target) and row["force"] == item["force"],
                "different prior result",
            )
            prior, base = base, target
            left, right = right, nxt
    return left, right, prior, base


def schedule(fine):
    if fine:
        return [(32, FINE), *((d, (1.0, *FINE)) for d in (24, 16, 8, 4, 2))]
    return [(d, FACTORS) for d in ORDER]


def solve(worker, v, u, seed, log, out, prefix=None):
    left, right, prior, base = resume(worker, seed, prefix)
    index = 0
    for d, factors in schedule(prefix is not None):
        target = PARENT + SPAN / d
        log({"kind": "target", "divisor": d, "from": base, "gravity": target})
        for factor in factors:
            if worker.count > 408:
                return "budget"
            guess = predict(left, right, (target - base) / (base - prior), factor, v)
            candidate = step(worker, v, u, guess, target, base, log, index, factor, out)
            index += 1
            if candidate is not None:
                prior, base = base, target
                left, right = right, candidate
                break
        else:
            return "stopped"
    return "complete"


def run(lab, pilot, curve, resumed, output, prefix=None):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and (prefix is None or not output.is_relative_to(prefix))
        and all(not output.is_relative_to(p) for p in (lab, pilot, curve, resumed)),
        "fresh folder",
    )
    src = events(resumed / "amplitude.jsonl")
    require(
        src[-3]["kind"] == "best" and src[-3]["passed"] and src[-3]["nm"] == -1000,
        "missing replacement",
    )
    seed = np.fromfile(resumed / "shift--1000.bin", "<f8")
    output.mkdir()
    with (output / "secant.jsonl").open("xb") as f:

        def log(event):
            f.write(canonical(event) + b"\n")
            f.flush()

        with session(lab, log, verify=check, mode=MODE) as worker:
            _, _, v, u = axes(worker, pilot, curve)
            status = solve(worker, v, u, seed, log, output, prefix)
            log({"kind": "done", "status": status, "samples": worker.count})


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("lab", "pilot", "curve", "resumed", "output"):
        cli.add_argument(name, type=lambda s: Path(s).resolve())
    cli.add_argument("--prefix", type=lambda s: Path(s).resolve())
    run(**vars(cli.parse_args()))
