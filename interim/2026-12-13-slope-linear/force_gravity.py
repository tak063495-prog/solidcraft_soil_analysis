"""Trace local force balance while allowing the body-force fraction to vary."""

import argparse
import math
from pathlib import Path

import ijson
import late_switch
import numpy as np
from compare import canonical, events, load, require
from experiment import ROOT
from force_curve import constrained, pilot
from force_lab import PROJECTION
from force_session import digest, open_session
from late_linear import DIM
from soft_direction import factor, iterate, unit
from step_directions import mapping

TARGET = 4069 / 4096
PARENT = 4068 / 4096
LEVELS = (-100, 0, 40, 60, 80, 100, 200, 400)


def load_vector(job, layout):
    late_switch.validate(job)
    mesh = load(job / "inputs/mesh.json")
    index = mapping(layout, mesh)
    initialization = load(job / "inputs/ground.json")["initialization"]
    require(
        initialization["geostatic"]["initial_boundary_factor"] == 0
        and initialization["surface_surcharge_kpa"] == 0
        and initialization["water_level_m"] is None,
        "not a pure body load",
    )

    def values(key):
        with (job / "incomplete.json").open("rb") as f:
            data = np.array(next(ijson.items(f, key, use_float=True)))
        require(
            data.shape == (9963 * 3,) and np.isfinite(data).all(), "invalid load vector"
        )
        return data

    holding = values("geostatic.initial_holding_load_kn")
    old = values("last_committed.applied_nodal_load_kn")
    scale = load(PROJECTION / "summary.json")["initial"]["scale_kn"]
    require(
        np.allclose(old, -PARENT * holding, atol=1e-15, rtol=1e-14)
        and math.isclose(TARGET * np.linalg.norm(holding), scale, rel_tol=1e-13),
        "expected zero seed and proportional target",
    )
    return holding.reshape(-1, 3)[tuple(index)], float(np.linalg.norm(holding))


def corrected_force(b, holding, norm, progress):
    require(0 < progress <= 1 and norm > 0, "invalid gravity")
    r = b - (progress - TARGET) * holding
    return r, float(np.linalg.norm(r) / max(progress * norm, 1.0))


def solve(worker, state, ref, v, holding, norm, log):
    level, x, g = state
    for k in range(10):
        h = level * 1e-6
        require(abs(v @ (x - ref) - h) < 1e-13, "amplitude drift")
        row, a, b = worker.sample(x, True)
        event = {
            "kind": "gravity",
            "microns": level,
            "step": k,
            "id": row["id"],
            "progress": g,
        }
        if b is None:
            log(event | {"status": "shortage"})
            return None
        r, force = corrected_force(b, holding, norm, g)
        event.update(force=force, original_force=row["force"])
        d, _, stats = constrained(a, r, v, holding)
        dg = stats["remaining_kn"]
        event.update(increment=dg, error=stats["error"], slope=-stats["stiffness_kn_m"])
        if force <= 1e-10:
            log(event | {"status": "balanced"})
            return x, g, event
        if not stats["error"] <= 1e-10 or k == 9:
            log(event | {"status": "limit"})
            return None
        log(event | {"status": "correct"})
        for j in range(8):
            alpha = 2.0**-j
            point = x + d * alpha
            target = g + alpha * dg
            if (
                np.linalg.norm(point) > 0.01
                or not PARENT - 1 / 4096 <= target <= TARGET + 1 / 4096
            ):
                continue
            proposal, _, value = worker.sample(point)
            estimate = (
                None
                if value is None
                else corrected_force(value, holding, norm, target)[1]
            )
            take = estimate is not None and estimate < force * (1 - 1e-4 * alpha)
            log(
                {
                    "kind": "line",
                    "id": proposal["id"],
                    "alpha": alpha,
                    "force": estimate,
                    "progress": target,
                    "take": take,
                }
            )
            if take:
                x, g = point, target
                break
        else:
            return None


def seeds(curve):
    trace = events(curve / "curve.jsonl")
    require(
        trace[-3]["reason"] == "no_bracket" and trace[-1]["accepted"] is False,
        "wrong curve",
    )
    response = {e["id"]: e for e in trace if e["kind"] == "response"}
    table = {}
    for e in trace:
        if e["kind"] == "corrector" and e["status"] == "balanced_transverse":
            m = round(e["h_m"] * 1e6)
            raw = (curve / f"point-{m * 1000000}.bin").read_bytes()
            require(
                len(raw) == DIM * 8 and digest(raw) == response[e["id"]]["step"],
                "changed seed",
            )
            table[m] = np.frombuffer(raw, "<f8")
    (basis,) = (e for e in trace if e["kind"] == "basis")
    return table, basis["v"]


def run(job, layout, folder, seed, curve, output, *, continuation=False):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and all(
            not output.is_relative_to(root)
            for root in (job, layout, folder, seed, curve)
        ),
        "fresh result folder",
    )
    holding, norm = load_vector(job, layout)
    ref, expected = pilot(seed)
    table, signature = seeds(curve)
    output.mkdir()
    with (output / "gravity.jsonl").open("xb") as stream:

        def log(row):
            stream.write(canonical(row) + b"\n")
            stream.flush()

        with open_session(folder, log) as worker:
            worker.sample(np.zeros(DIM), True)
            row, a, b = worker.sample(ref, True)
            require(row["force"] == expected, "different predictor")
            lu = factor(a)
            x = lu.solve(b)
            _, v, u = iterate(a, x, unit(x), decomposition=lu)
            require(digest(v.tobytes()) == signature, "different amplitude axis")
            log(
                {
                    "kind": "load",
                    "norm": norm,
                    "vector": digest(holding.tobytes()),
                    "v": signature,
                    "projected_kn": float(u @ holding),
                }
            )
            solved = {}
            for m in (*LEVELS[1:], LEVELS[0]) if continuation else LEVELS:
                initial = PARENT if continuation else TARGET
                if solved:
                    near = min(solved, key=lambda n: abs(n - m))
                    previous, initial = solved[near]
                    start = previous + (m - near) * 1e-6 * v
                elif m in table:
                    start = table[m]
                else:
                    start = table[40] + (table[100] - table[40]) * ((m - 40) / 60)
                result = solve(worker, (m, start, initial), ref, v, holding, norm, log)
                if result is None:
                    log({"kind": "end_point", "microns": m, "status": "stopped"})
                    print(m, "stopped", flush=True)
                    if continuation and (m == 0 or worker.count > 415):
                        break
                    continue
                y, g, item = result
                if continuation:
                    solved[m] = y, g
                y.astype("<f8").tofile(output / f"gravity-{m}.bin")
                log(
                    {
                        "kind": "end_point",
                        "microns": m,
                        "status": "balanced",
                        "id": item["id"],
                    }
                )
                print(m, g * 4096, item["force"], item["slope"], flush=True)
                if worker.count > 415:
                    break
            log(
                {
                    "kind": "diagnostic",
                    "reason": "gravity_sweep",
                    "samples": worker.count,
                }
            )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    keys = ("job", "layout", "folder", "seed", "curve", "output")
    for key in keys:
        cli.add_argument(key, type=Path)
    cli.add_argument("--continuation", action="store_true")
    args = cli.parse_args()
    run(*(getattr(args, key).resolve() for key in keys), continuation=args.continuation)
