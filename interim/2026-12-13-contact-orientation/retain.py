"""Reintegrate all face rules at the same symmetric equilibrium trajectory."""

import argparse
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DEFAULT = HERE.with_name("2026-12-13-contact-orders")
sys.path[:0] = [
    str(HERE.parents[1] / "tools"),
    str(HERE.with_name("2026-12-12-contact-refinement")),
]
import compare_wet_joint_quadrature as study
import run_wet_joint_quadrature as driver
from audit import WIDTH, material
from compare_wet_joint_quadrature import require, sha
from wet_contact_rules import RULES

LAW = {
    "normal_stiffness_kpa_m": 1e6,
    "tangential_stiffness_kpa_m": 2e5,
    "friction_coefficient": 0.3,
}


def same_model(model):
    require(model["material"] == LAW, "unexpected material")
    weights = np.array(model["area"])
    trace = np.array(model["trace"])
    n = len(weights)
    np.testing.assert_array_equal(model["normal"], np.tile([0, 0, 1], (n, 1)))
    require(trace.shape == (n, 50) and np.isfinite(trace).all(), "invalid trace")
    return weights, trace


def replay(models, source, clock):
    # Match each active point on its own trace. The flat return map is
    # formulated in displacement units separately from the Rust projector.
    weights, matrices = zip(*(same_model(models[r]) for r in RULES), strict=True)
    c = np.concatenate(matrices)
    slices = np.cumsum([0] + list(map(len, weights)))
    jump = np.zeros((len(c), 3))
    tau = slip = np.zeros((len(c), 2))
    samples = []
    counts = np.zeros(len(c), dtype=np.int64)
    worst = 0.0
    with source.open() as f:
        for (stage, t), line in zip(clock, f, strict=True):
            row = json.loads(line)
            require((stage, t) == (row["phase"], row["t"]), "wrong displacement clock")
            target = c @ np.asarray(row["x"]).reshape(50, 3)
            count = np.maximum(
                1, np.ceil(np.linalg.norm(target - jump, axis=1) / WIDTH)
            ).astype(int)
            q, ds, _ = material(jump, target, tau, count)
            counts += count
            slip = slip + ds
            tau = q[:, :2]
            jump = target
            difference = np.max(abs(q[slices[-2] :] - np.asarray(row["traction"])))
            require(
                np.isfinite(difference) and difference < 1e-8,
                "symmetric traction mismatch",
            )
            worst = max(worst, float(difference))
            if t * 64 == int(t * 64):
                samples.append(
                    [
                        [*(a @ slip[i:j]), 0.0]
                        for a, i, j in zip(
                            weights, slices[:-1], slices[1:], strict=True
                        )
                    ]
                )
    paths = np.array(samples)
    require(
        paths.shape == (448, 4, 3) and np.isfinite(paths).all(), "wrong anchor coverage"
    )
    return dict(zip(RULES, paths.transpose(1, 0, 2), strict=True)), {
        "maximum_traction_difference_kpa": worst,
        "partitions": dict(
            zip(RULES, map(int, np.add.reduceat(counts, slices[:-1])), strict=True)
        ),
    }


def collect(orders, rotations, q, output):
    require(not output.exists(), "output exists")
    base, clock, _ = study.references()
    files = {}
    models = {}
    retained = {}
    for rule in RULES:
        root = orders if rule == "duffy" else rotations
        folder = root / (f"order-{q}" if rule == "duffy" else f"{rule}-{q}")
        binary = root / "soil-fem-3d.exe"
        meta, fields = study.read_level(folder, q, clock, base, rule=rule)
        shared = study.raw_inputs(folder, q, meta, binary)
        if rule == "duffy":
            reference = shared
            digest = sha(binary)
            retained_meta, _ = study.read_level(DEFAULT, q, clock, base)
            require(retained_meta == meta, "base order changed")
        else:
            require(
                shared == reference and sha(binary) == digest,
                "bulk, load, grid or solver changed",
            )
            retained[rule] = folder / f"q{q}"
        study.check_material(
            json.loads((folder / f"q{q}" / "material.json").read_bytes()), meta
        )
        raw = folder / f"raw-{q}"
        models[rule] = json.loads((raw / "operators.json").read_bytes())
        files[rule] = {
            name: meta[name + "_sha256"]
            for name in ("principal", "steps", "increments", "operators")
        }
        if rule == "symmetric":
            source = raw / "steps.jsonl"
            target = fields["signed_area_integral"]
    paths, report = replay(models, source, clock)
    require(sha(source) == files["symmetric"]["steps"], "source changed during replay")
    error = float(np.max(abs(paths["symmetric"] - target)))
    require(error < 1e-13, "symmetric integral mismatch")
    agreement = float(
        np.max(abs(np.mean([paths[k] for k in RULES[:3]], axis=0) - paths["symmetric"]))
    )
    require(agreement < 1e-13, "fixed-history union mismatch")
    output.mkdir(parents=True)
    for rule, path in retained.items():
        dest = output / rule / f"q{q}"
        dest.mkdir(parents=True)
        for name in ("cost.json", "material.json", "principal.npz", "increments.npz"):
            shutil.copyfile(path / name, dest / name)
    np.savez_compressed(output / "fixed.npz", **paths)
    report.update(
        order=q,
        files=files,
        solver_sha256=digest,
        fixed_sha256=sha(output / "fixed.npz"),
        maximum_integral_difference_m3=error,
        maximum_average_difference_m3=agreement,
    )
    with (output / "fixed.json").open("x", newline="\n") as f:
        print(json.dumps(report, indent=2, allow_nan=False), file=f)
    return report


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("orders", type=Path)
    cli.add_argument("rotations", type=Path)
    cli.add_argument("order", type=int, choices=driver.SINGLE_ORDERS)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    print(collect(args.orders, args.rotations, args.order, args.output))
