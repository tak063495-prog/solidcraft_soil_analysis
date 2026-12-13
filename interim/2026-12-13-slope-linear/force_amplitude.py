"""Scan a fixed load after restoring the same three accepted material updates."""

import argparse
import gzip
from pathlib import Path

import numpy as np
from compare import canonical, events, load, require
from experiment import HERE, ROOT
from force_curve import TRANSVERSE
from force_follow import MODE, check
from force_follow_path import saved, verify_step
from force_gravity import PARENT
from force_mixing import Mixer
from force_native_path import axes, measures, search
from force_native_session import session
from force_nested import SPAN
from force_session import digest
from late_linear import DIM

SOURCE = HERE / "native-follow"
BASE = PARENT + SPAN / 112
GOAL = PARENT + SPAN / 96
SHIFTS = (-250, 250, -1000, 1000, -2000, 2000, 4000, 8000)


def coordinates():
    prior = load(SOURCE / "summary.json")["trials"]
    require([row["divisor"] for row in prior] == [256, 128, 112, 96], "wrong sequence")
    steps = {}
    for row in prior:
        d = row["divisor"]
        x = (
            np.frombuffer(
                gzip.decompress((SOURCE / f"point-{d}.bin.gz").read_bytes()), "<f8"
            )
            if row["updates"]
            else saved(d)
        )
        require(
            x.shape == (DIM,) and digest(x.tobytes()) == row["step"],
            "wrong previous point",
        )
        steps[d] = x
    return prior, steps


def restore(worker):
    prior, steps = coordinates()
    base = PARENT
    for row in prior:
        d = row["divisor"]
        g = PARENT + SPAN / d
        result, _, _ = worker.sample(steps[d], g, 5)
        ok = verify_step(result, base, g)
        require(
            ok == row["passed"] == (d != 96)
            and result["force"] == row["corrected"]
            and result["strain"] == row["strain"]
            and base == row["base"]
            and g == row["gravity"],
            "history not restored",
        )
        if ok:
            base = g
    return steps[112], steps[96]


def direction(left, right, axis):
    vec = right - left
    projection = float(axis @ vec)
    require(
        projection > 1e-12 and np.isfinite(projection), "invalid predictor orientation"
    )
    return vec / projection


def observe(worker, x, origin, v, u, nm, status):
    offset = float(v @ (x - origin))
    require(abs(offset - nm * 1e-9) <= 1e-13, "missed displacement")
    event, _, residual = worker.sample(x, GOAL, 3)
    transverse, along = measures(residual, u, event["scale_kn"])
    require(
        event["from"] == BASE
        and event["used"] == 129600
        and (status != "transverse" or transverse <= TRANSVERSE),
        "unverified response",
    )
    return {
        "kind": "measured",
        "id": event["id"],
        "nm": nm,
        "offset_m": offset,
        "step": digest(x.astype("<f8").tobytes()),
        "change_m": float(np.linalg.norm(x - origin)),
        "force": event["force"],
        "transverse": transverse,
        "along_kn": along,
        "status": status,
    }


def winner(items):
    eligible = [
        item
        for item in items
        if item["status"] == "transverse"
        and item["transverse"] <= TRANSVERSE
        and np.isfinite(item["force"])
    ]
    require(eligible, "no usable point")
    return min(eligible, key=lambda item: item["force"])


def resume_point(folder, nm, origin, v):
    rows = [
        item
        for item in events(folder / "amplitude.jsonl")
        if item["kind"] == "measured" and item["nm"] == nm
    ]
    require(
        len(rows) == 1 and rows[0]["status"] == "iteration_limit", "no unfinished point"
    )
    raw = (folder / f"shift-{nm}.bin").read_bytes()
    x = np.frombuffer(raw, "<f8")
    require(
        x.shape == origin.shape
        and digest(raw) == rows[0]["step"]
        and abs(v @ (x - origin) - nm * 1e-9) < 1e-13,
        "wrong restart point",
    )
    return x


def scan(worker, v, u, log, output, shifts, *, mix=False, resume=None):
    left, origin = restore(worker)
    step = direction(left, origin, v)
    items = []
    for nm in (0, *shifts):
        if worker.count > 430:
            break
        x = origin + nm * 1e-9 * step
        if nm and resume is not None:
            x = resume_point(resume, nm, origin, v)
        log({"kind": "start", "nm": nm, "step": digest(x.tobytes())})
        status = "transverse"
        if nm:
            status, x = search(
                worker, x, GOAL, v, u, log, accelerate=Mixer() if mix else None
            )
            if x is None:
                log({"kind": "aborted", "nm": nm, "status": status})
                break
        item = observe(worker, x, origin, v, u, nm, status)
        with (output / f"shift-{nm}.bin").open("xb") as stream:
            stream.write(x.astype("<f8").tobytes())
        log(item)
        items.append(item)
        print(
            nm,
            status,
            item["force"],
            item["along_kn"],
            item["transverse"],
            worker.count,
            flush=True,
        )
    best = winner(items)
    x = np.fromfile(output / f"shift-{best['nm']}.bin", "<f8")
    require(digest(x.tobytes()) == best["step"], "changed best point")
    trial, _, _ = worker.sample(x, GOAL, 5)
    passed = verify_step(trial, BASE, GOAL)
    require(trial["force"] == best["force"], "changed trial force")
    log(
        {
            "kind": "best",
            "nm": best["nm"],
            "id": trial["id"],
            "passed": passed,
            "complete": len(items) == len(shifts) + 1,
        }
    )
    print("native trial", best["nm"], passed, trial["strain"], flush=True)


def run(lab, seed, curve, output, shifts, mix=False, resume=None):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and all(not output.is_relative_to(p) for p in (lab, seed, curve))
        and (resume is None or (mix and not output.is_relative_to(resume)))
        and 0 < len(shifts) <= 12
        and len(set(shifts)) == len(shifts)
        and all(0 < abs(n) <= 32000 for n in shifts),
        "fresh directory and distinct shifts required",
    )
    output.mkdir()
    with (output / "amplitude.jsonl").open("xb") as stream:

        def log(item):
            stream.write(canonical(item) + b"\n")
            stream.flush()

        with session(lab, log, verify=check, mode=MODE) as worker:
            _, _, v, u = axes(worker, seed, curve)
            log(
                {
                    "kind": "axis",
                    "v": digest(v.tobytes()),
                    "u": digest(u.tobytes()),
                    "shifts": shifts,
                    **({"mix": True, "resumed": resume is not None} if mix else {}),
                }
            )
            scan(worker, v, u, log, output, shifts, mix=mix, resume=resume)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("lab", "seed", "curve", "output"):
        cli.add_argument(name, type=lambda s: Path(s).resolve())
    cli.add_argument("--shifts", type=int, nargs="+", default=SHIFTS)
    cli.add_argument("--mix", action="store_true")
    cli.add_argument("--resume", type=lambda s: Path(s).resolve())
    run(**vars(cli.parse_args()))
