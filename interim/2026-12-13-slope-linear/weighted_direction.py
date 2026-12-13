"""Check the held-out weighted predictor against the original correction direction."""

import argparse
import json
from pathlib import Path

import late_switch
import numpy as np
from compare import load, require
from experiment import HERE, replay
from late_linear import read_system
from recheck_audit import write
from soft_direction import iterate, unit
from step_directions import mapping, measure


def calculate(job, original, weighted, work):
    late_switch.validate(job)
    mesh = load(job / "inputs/mesh.json")
    index = mapping(work, mesh)
    report = load(HERE / "partition-weighted/summary.json")
    (item,) = (row for row in report["interventions"] if not row["used"])
    require(
        item["solve"] == 7
        and not item["used"]
        and report["screen"]["winner"] == 2
        and report["input"] == late_switch.FAILED,
        "different held-out result",
    )
    first = original / "probe-43-final.bin"
    reference = load(HERE / "step-directions/directions.json")["rows"][0]
    system = weighted / "probe-7-system.bin"
    vector = weighted / "probe-7-final.bin"
    require(
        replay.sha(first) == reference["sha256"]
        and replay.sha(system) == item["matrix_rhs_sha256"]
        and replay.sha(vector) == item["final"]["solution_sha256"],
        "changed system or reference",
    )
    x = np.fromfile(vector, dtype="<f8")
    ref = unit(np.fromfile(first, dtype="<f8"))
    a, b = read_system(system.read_bytes())
    u = np.zeros((9963, 3))
    u[tuple(index)] = x
    stats = measure(u, x, b, ref)
    samples, right, left = iterate(a, x, ref)
    result = {
        "measure": stats,
        "reference": reference["sha256"],
        "system": item["matrix_rhs_sha256"],
        "samples": samples,
        "right_cosine_to_first": float(right @ ref),
        "projected_load_kn": float(left @ b),
    }
    print(stats["max_node"], stats["cosine_to_first"], samples[-1])
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("job", "original", "weighted", "work", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = calculate(args.job, args.original, args.weighted, args.work)
    write(
        args.output,
        (json.dumps(data, indent=2, allow_nan=False) + "\n").encode(),
        args.check,
    )
