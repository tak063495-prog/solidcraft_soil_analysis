"""Cross-project the tangent change, then audit each integration point independently."""

import argparse
import json
import math
import subprocess
from pathlib import Path

import numpy as np
import tangent_build
from compare import canonical, load, require
from experiment import HERE, ROOT, replay
from force_curve import pilot, transverse
from force_gravity import seeds
from force_session import digest, open_session, point
from late_linear import DIM
from retain import BINARY
from soft_direction import factor, iterate, unit

AMPLITUDES = (40, 100)
WIDTHS = (1e-8, 1e-7, 1e-6)
REFERENCE = HERE / "force-path/summary.json"


def directions(a, v, u):
    """Return the scalar stiffness, normalized adjoint and primal displacement."""
    lu = factor(a)
    primal = lu.solve(u)
    dual = lu.solve(v, trans="T")
    stiffness = 1 / float(v @ primal)
    primal *= stiffness
    dual /= u @ dual
    error_l = float(np.linalg.norm(a.T @ dual - stiffness * v))
    error_r = float(np.linalg.norm(a @ primal - stiffness * u))
    require(
        abs(u @ dual - 1) < 1e-12
        and abs(v @ primal - 1) < 1e-12
        and max(error_l, error_r) < 1e-7 * abs(stiffness),
        "unresolved primal or dual constraint",
    )
    return (
        {
            "kn_m": stiffness,
            "adjoint_error_kn_m": error_l,
            "primal_error_kn_m": error_r,
        },
        dual,
        primal,
    )


def endpoints(worker, seed, curve):
    ref, expected = pilot(seed)
    table, signature = seeds(curve)
    known = {r["microns"]: r for r in load(REFERENCE)["curve"]}
    worker.sample(np.zeros(DIM), True)
    row, a, b = worker.sample(ref, True)
    require(row["force"] == expected, "pilot mismatch")
    lu = factor(a)
    x = lu.solve(b)
    _, v, u = iterate(a, x, unit(x), decomposition=lu)
    require(digest(v.tobytes()) == signature, "changed orientation")
    matrices = []
    states = []
    for m in AMPLITUDES:
        step = table[m]
        row, a, b = worker.sample(step, True)
        require(
            abs(v @ (step - ref) - m * 1e-6) < 1e-13
            and row["force"] == known[m]["force"]
            and float(u @ b) == known[m]["along_kn"]
            and np.linalg.norm(transverse(b, u)) / row["scale_kn"] < 1e-10,
            "wrong endpoint",
        )
        record, left, right = directions(a, v, u)
        require(record["kn_m"] == known[m]["stiffness_kn_m"], "changed stiffness")
        matrices.append(a)
        states.append(record | {"microns": m, "offset": digest(step.tobytes())})
        if m == AMPLITUDES[0]:
            dual = left
        else:
            primal = right
    data = []
    offsets = [table[m] for m in AMPLITUDES]
    for step, a, state in zip(offsets, matrices, states, strict=True):
        reduced = float(dual @ (a @ primal))
        require(abs(reduced - state["kn_m"]) < 1e-9, "cross projection mismatch")
        data.append(state | {"projected_kn_m": reduced, "differences_kn_m": []})
        for h in WIDTHS:
            # Target minus internal force has the opposite sign to the tangent.
            pair = [worker.sample(step + sign * h * primal)[2] for sign in (-1, 1)]
            require(all(p is not None for p in pair), "uncovered finite difference")
            data[-1]["differences_kn_m"].append(
                float(dual @ (pair[0] - pair[1]) / (2 * h))
            )
    delta = float(dual @ ((matrices[1] - matrices[0]) @ primal))
    require(
        math.isclose(delta, states[1]["kn_m"] - states[0]["kn_m"], abs_tol=1e-9),
        "cross difference identity",
    )
    return {
        "states": data,
        "delta_kn_m": delta,
        "dual": digest(dual.tobytes()),
        "primal": digest(primal.tobytes()),
    }, b"".join(x.astype("<f8").tobytes() for x in [*offsets, dual, primal])


def check_trace(trace, binary):
    ref = load(REFERENCE)
    source, start, reject, outcome = trace
    require(
        source["kind"] == "source"
        and source["binary"] == binary
        and source["mode"] == tangent_build.MODE
        and source["parent"] == ref["parent"]
        and source["input"] == ref["input"]
        and source["settings"]["tangent_perturbation"] == 1e-9
        and source["settings"]["relative_force_tolerance"] == 1e-8
        and source["settings"]["relative_linear_tolerance"] == 1e-10
        and start["kind"] == "attempt_started"
        and start["progress"] == reject["progress"] == ref["target"]
        and reject["kind"] == "rejected"
        and outcome["kind"] == "outcome"
        and outcome["accepted"] is False
        and outcome["state"] == ref["parent"]
        and outcome["progress"] == ref["start"]
        and outcome["reason"]
        == reject["reason"]
        == "numerical solve failed: local stiffness diagnostics complete",
        "unexpected change in parent or probe",
    )


def run(lab, seed, curve, build, output):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and all(not output.is_relative_to(p) for p in (lab, seed, curve, build)),
        "new output folder required",
    )
    meta = tangent_build.check(build)
    require(meta == load(build / "build.json"), "changed build")
    output.mkdir()
    with (output / "global.jsonl").open("xb") as stream:

        def log(row):
            stream.write(canonical(row) + b"\n")
            stream.flush()

        with open_session(lab, log) as worker:
            fields, raw = endpoints(worker, seed, curve)
            print(fields["states"], flush=True)
    require(not (output / "stop").exists(), "stopped before material check")
    with (output / "local.jsonl").open("xb") as stream:
        subprocess.run(
            [build / BINARY, build, tangent_build.MODE],
            input=point() + raw,
            stdout=stream,
            cwd=output,
            check=True,
        )
    trace = [json.loads(r) for r in (output / "local.jsonl").read_bytes().splitlines()]
    check_trace(trace, meta["binary"])
    require(tangent_build.check(build) == meta, "changed during evaluation")
    fields["files"] = {
        f: replay.sha(output / f) for f in ("global.jsonl", "local.jsonl", "points.bin")
    }
    (output / "summary.json").write_bytes(canonical(fields) + b"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("lab", "seed", "curve", "build", "output"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    run(*(p.resolve() for p in vars(args).values()))
