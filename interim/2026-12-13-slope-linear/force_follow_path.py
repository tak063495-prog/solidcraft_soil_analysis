"""Update the displacement predictor when reusing the independent endpoints stops working."""

import argparse
import gzip
from pathlib import Path

import numpy as np
from compare import canonical, load, require
from experiment import HERE, ROOT
from force_chain_report import MATCH, ORDER
from force_follow import MODE, check
from force_gravity import PARENT
from force_native_path import axes, search
from force_native_session import session
from force_nested import SPAN
from force_session import digest

REPLAY = HERE / "native-check"


def saved(d):
    raw = gzip.decompress((MATCH / f"point-{d}.bin.gz").read_bytes())
    require(
        digest(raw) == load(MATCH / "summary.json")["points"][str(d)]["step"],
        "changed predictor",
    )
    return np.frombuffer(raw, "<f8")


def verify_step(event, base, gravity):
    ok = event["trial_zero"] is not None
    require(
        event["from"] == base < event["gravity"] == gravity
        and event["required"] == 129600
        and event["used"] == 129600
        and event["mode"] == 5
        and (
            (
                ok
                and event["force"] == event["trial_zero"] <= 1e-8
                and 0 <= event["strain"] <= 0.05
            )
            or (not ok and event["strain"] is None and event["force"] > 1e-8)
        ),
        "invalid path step",
    )
    return ok


def follow(worker, v, u, log, folder):
    base = PARENT
    prior = {
        item["divisor"]: item for item in load(REPLAY / "summary.json")["sequential"]
    }
    for d in ORDER:
        g = PARENT + SPAN / d
        x = saved(d)
        log({"kind": "stage", "divisor": d, "gravity": g, "from": base})
        start, _, _ = worker.sample(x, g, 3)
        require(start["from"] == base and start["used"] == 129600, "displaced parent")
        if d in prior:
            require(
                prior[d]["from"] == base and prior[d]["corrected"] == start["force"],
                "changed replay",
            )
        status = "reused"
        if start["force"] > 1e-8:
            status, x = search(worker, x, g, v, u, log)
            if status != "transverse":
                log({"kind": "stop", "reason": status})
                return status
        raw = x.astype("<f8").tobytes()
        with (folder / f"point-{d}.bin").open("xb") as f:
            f.write(raw)
        final, _, _ = worker.sample(x, g, 5)
        ok = verify_step(final, base, g)
        log(
            {
                "kind": "final",
                "divisor": d,
                "id": final["id"],
                "status": status,
                "passed": ok,
            }
        )
        print(d, status, start["force"], final["force"], ok, flush=True)
        if not ok:
            return "force"
        base = g
    return "complete"


def run(lab, seed, curve, output):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and all(not output.is_relative_to(p) for p in (lab, seed, curve)),
        "fresh folder",
    )
    output.mkdir()
    with (output / "follow.jsonl").open("xb") as stream:

        def log(row):
            stream.write(canonical(row) + b"\n")
            stream.flush()

        with session(lab, log, verify=check, mode=MODE) as worker:
            _, _, v, u = axes(worker, seed, curve)
            log({"kind": "axis", "v": digest(v.tobytes()), "u": digest(u.tobytes())})
            status = follow(worker, v, u, log, output)
            log({"kind": "done", "reason": status, "samples": worker.count})


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("lab", "seed", "curve", "output"):
        cli.add_argument(name, type=lambda s: Path(s).resolve())
    run(**vars(cli.parse_args()))
