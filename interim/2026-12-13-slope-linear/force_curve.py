"""Track the unbalanced component at fixed displacement along one reference direction."""

import argparse
from pathlib import Path

import numpy as np
from compare import canonical, events, require
from experiment import ROOT
from force_session import digest, open_session
from late_linear import DIM
from soft_direction import factor, iterate, unit

TRANSVERSE = 1e-10
STEPS = (10, 40, 100, 200, 400, 800, 1600, 3200)


def transverse(b, u):
    return b - u * (u @ b)


def constrained(a, b, v, u):
    """Solve A d + u lambda = b, v^T d = 0 by elimination."""
    lu = factor(a)
    load = lu.solve(u)
    denom = float(v @ load)
    require(np.isfinite(denom) and abs(denom) > 1e-12, "singular constraint")
    slope = 1 / denom
    predictor = load * slope
    force = float(v @ lu.solve(b)) * slope
    d = lu.solve(b - force * u)
    extra = float(v @ d) * slope
    force += extra
    d -= extra * load
    error = float(np.linalg.norm(a @ d + force * u - b) / np.linalg.norm(b))
    require(abs(v @ d) < 1e-14 and abs(v @ predictor - 1) < 1e-12, "changed amplitude")
    return (
        d,
        predictor,
        {"remaining_kn": force, "error": error, "stiffness_kn_m": slope},
    )


def correct(worker, start, offset, h, v, u, log):
    for k in range(9):
        require(abs(v @ (offset - start) - h) < 1e-13, "amplitude drift")
        if np.linalg.norm(offset) > 0.01:
            return "outside", None, None, None
        row, a, b = worker.sample(offset, True)
        base = {"kind": "corrector", "id": row["id"], "step": k, "h_m": h}
        if b is None:
            log(base | {"status": "shortage"})
            return "shortage", None, None, None
        scale = row["scale_kn"]
        r = np.linalg.norm(transverse(b, u)) / scale
        item = base | {
            "transverse": float(r),
            "along_kn": float(u @ b),
            "force": row["force"],
        }
        if row["force"] <= 1e-8:
            log(item | {"status": "check_original"})
            return "check_original", offset, None, item
        d, pred, fields = constrained(a, b, v, u)
        item.update(fields)
        if r <= TRANSVERSE:
            log(item | {"status": "balanced_transverse"})
            return "balanced_transverse", offset, pred, item
        if fields["error"] > 1e-10 or k == 8:
            status = "linear_limit" if fields["error"] > 1e-10 else "iteration_limit"
            log(item | {"status": status})
            return status, None, None, item
        log(item | {"status": "correct"})
        for j in range(7):
            alpha = 2.0**-j
            trial = offset + alpha * d
            if np.linalg.norm(trial) > 0.01:
                continue
            candidate, _, value = worker.sample(trial)
            new = (
                None
                if value is None
                else float(np.linalg.norm(transverse(value, u)) / scale)
            )
            take = new is not None and new < r * (1 - 1e-4 * alpha)
            log(
                {
                    "kind": "line",
                    "id": candidate["id"],
                    "alpha": alpha,
                    "transverse": new,
                    "take": bool(take),
                }
            )
            if take:
                offset = trial
                break
        else:
            return "no_decrease", None, None, item


def pilot(folder):
    trace = events(folder / "predictor.jsonl")
    saved = (folder / "offset.bin").read_bytes()
    require(
        len(saved) == 8 * DIM
        and digest(saved) == trace[-4]["step"]
        and trace[-3]["force"] == trace[-4]["force"]
        and trace[-3]["reason"] == "no_decrease"
        and trace[-1]["accepted"] is False,
        "expected stalled pilot",
    )
    return np.frombuffer(saved, "<f8"), trace[-3]["force"]


def follow(worker, start, expected, log, output):
    worker.sample(np.zeros(DIM), True)
    row, a, b = worker.sample(start, True)
    require(row["force"] == expected, "changed pilot state")
    x = factor(a).solve(b)
    samples, v, u = iterate(a, x, unit(x))
    pair = samples[-1]
    require(
        max(pair["right_relative"], pair["left_relative"]) < 1e-5,
        "singular vectors not resolved",
    )
    log(
        {
            "kind": "basis",
            "pair": pair,
            "v": digest(v.tobytes()),
            "u": digest(u.tobytes()),
        }
    )

    def at(h, guess):
        status, point, predictor, item = correct(worker, start, guess, h, v, u, log)
        log({"kind": "end_point", "h_m": h, "status": status})
        print(h, status, item and item["force"], item and item["along_kn"], flush=True)
        if point is not None:
            point.astype("<f8").tofile(output / f"point-{round(h * 1e12)}.bin")
        return status, point, predictor, item

    center = at(0.0, start)
    if center[0] != "balanced_transverse":
        return center[0]
    for sign in (1, -1):
        last = center
        previous = 0.0
        for microns in STEPS:
            h = sign * microns * 1e-6
            result = at(h, last[1] + (h - previous) * last[2])
            if result[0] == "check_original":
                return "check_original"
            if result[0] != "balanced_transverse":
                break
            if result[3]["along_kn"] * last[3]["along_kn"] <= 0:
                log({"kind": "bracket", "first": previous, "second": h})
                return "bracket"
            previous, last = h, result
    return "no_bracket"


def run(folder, seed, output):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.is_relative_to(folder)
        and not output.is_relative_to(seed)
        and not output.exists(),
        "fresh result folder",
    )
    offset, force = pilot(seed)
    output.mkdir()
    with (output / "curve.jsonl").open("xb") as stream:

        def log(row):
            stream.write(canonical(row) + b"\n")
            stream.flush()

        with open_session(folder, log) as worker:
            reason = follow(worker, offset, force, log, output)
            log({"kind": "diagnostic", "reason": reason, "samples": worker.count})
    print(reason)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("folder", "seed", "output"):
        cli.add_argument(key, type=Path)
    args = cli.parse_args()
    run(args.folder.resolve(), args.seed.resolve(), args.output.resolve())
