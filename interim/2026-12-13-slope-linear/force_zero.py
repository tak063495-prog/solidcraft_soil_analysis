"""Bracket the remaining force at 4069/4096 with the original parent and one full step."""

import argparse
from pathlib import Path

import numpy as np
from compare import canonical, require
from experiment import ROOT
from force_curve import TRANSVERSE
from force_follow_path import verify_step
from force_gravity import PARENT, TARGET
from force_mixing import Mixer
from force_native_path import axes, measures, search
from force_native_session import session
from force_session import digest
from force_whole import MODE, check

PAIR = (
    "61992fef51c7ea13e492596484597c5d446fce12dd3ccb85422779d6e71e4763",
    "fc591e6c19fc67efe697b4c0f541dd61efab9125ca8037250d5748d845a62217",
)


def interpolate(a, b):
    x, r = a
    y, s = b
    require(r > 0 > s, "wrong signs")
    t = r / (r - s)
    return x + (y - x) * t, t


def solve(worker, v, u, direct, output, log):
    endpoints = []
    for i, sha in enumerate(PAIR):
        raw = (direct / f"point-{i}.bin").read_bytes()
        require(digest(raw) == sha, "changed bracket")
        x = np.frombuffer(raw, "<f8")
        row, _, b = worker.sample(x, TARGET, 3)
        err, along = measures(b, u, row["scale_kn"])
        require(err <= TRANSVERSE and row["from"] == PARENT, "invalid bracket")
        endpoints.append((x, along))
        log({"kind": "bracket", "index": i, "transverse": err, "along_kn": along})
    for i in range(8):
        if worker.count > 405:
            return "budget"
        x, t = interpolate(*endpoints)
        log({"kind": "start", "index": i, "step": digest(x.tobytes()), "t": t})
        status, val = search(worker, x, TARGET, v, u, log, accelerate=Mixer())
        if val is None:
            return status
        row, _, r = worker.sample(val, TARGET, 3)
        ratio, along = measures(r, u, row["scale_kn"])
        require(
            row["from"] == PARENT and row["used"] == row["required"], "changed parent"
        )
        raw = val.astype("<f8").tobytes()
        with (output / f"point-{i}.bin").open("xb") as f:
            f.write(raw)
        log(
            {
                "kind": "measured",
                "index": i,
                "id": row["id"],
                "status": status,
                "step": digest(raw),
                "force": row["force"],
                "transverse": ratio,
                "along_kn": along,
                "drift_m": float(v @ (val - x)),
            }
        )
        print(i, t, status, row["force"], ratio, along, worker.count, flush=True)
        if status != "transverse":
            return status
        if row["force"] <= 1e-8:
            trial, _, _ = worker.sample(val, TARGET, 5)
            require(
                verify_step(trial, PARENT, TARGET) and trial["force"] == row["force"],
                "invalid trial",
            )
            print("native full increment", trial, flush=True)
            return "passed"
        endpoints[int(along < 0)] = (val, along)
    return "limit"


def run(lab, pilot, curve, direct, output):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and all(not output.is_relative_to(p) for p in (lab, pilot, curve, direct)),
        "fresh output",
    )
    output.mkdir()
    with (output / "root.jsonl").open("xb") as f:

        def log(row):
            f.write(canonical(row) + b"\n")
            f.flush()

        with session(lab, log, verify=check, mode=MODE) as worker:
            _, _, v, u = axes(worker, pilot, curve)
            status = solve(worker, v, u, direct, output, log)
            log({"kind": "done", "status": status, "samples": worker.count})


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("lab", "pilot", "curve", "direct", "output"):
        cli.add_argument(name, type=lambda s: Path(s).resolve())
    run(**vars(cli.parse_args()))
