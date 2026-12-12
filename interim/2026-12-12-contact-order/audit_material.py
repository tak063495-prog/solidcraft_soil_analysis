"""Rebuild both trace operators and replay the complete Coulomb history in NumPy."""

import argparse
import json
from pathlib import Path
from types import SimpleNamespace
import sys

import numpy as np
from run import geometry, ref, sha, P3

sys.path.insert(0, str(P3.parents[1] / "tools"))
import wet_contact_rules as rules
from compare_wet_joint_quadrature import (
    read_level,
    references,
    raw_inputs,
    SINGLE_ORDERS,
)


def replay(folder, order, solver, rule="duffy"):
    base, clock, _ = references()
    meta, native = read_level(folder, order, clock, base, rule=rule)
    system = raw_inputs(folder, order, meta, solver)
    path = folder / f"raw-{order}"
    model = json.loads((path / "operators.json").read_text())
    inputs = [
        json.loads((ref.ROOT / "examples" / (s + ".json")).read_bytes())
        for s in (
            "joint-water-column-tet10-mesh",
            "ground-joint-water-mc",
            "stages-joint-water-cycle",
        )
    ]
    active = rules.build(inputs, 4, order, rule, geometry)
    common = geometry(inputs, 4, 6)
    assert system["material"] == inputs[-1]["joint_system"]["joints"][0]["material"]
    cols = np.any(active.scalar_c != 0, axis=0)
    C = np.ascontiguousarray(
        np.vstack((active.scalar_c[:, cols], common.scalar_c[:, cols]))
    )
    np.testing.assert_array_equal(C, model["trace"] + model["observation"])
    np.testing.assert_array_equal(active.area, model["area"])
    law = SimpleNamespace(
        **{
            k: np.concatenate([getattr(g.system, k) for g in (active, common)])
            for k in ("normal", "kn", "kt", "mu")
        }
    )
    np.testing.assert_array_equal(
        law.normal, model["normal"] + model["observation_normal"]
    )
    force = jump = slip = np.zeros_like(law.normal)
    n = len(active.area)
    anchor = 0
    worst = np.zeros(4)
    partitions = 0
    with (path / "steps.jsonl").open() as stream:
        for (phase, t), line in zip(clock, stream, strict=True):
            row = json.loads(line)
            assert (phase, t) == (row["phase"], row["t"])
            target = C @ np.asarray(row["x"]).reshape(-1, 3)
            count = np.maximum(
                1, np.ceil(np.linalg.norm(target - jump, axis=1) / 5e-5)
            ).astype(int)
            partitions += int(count[:n].sum())
            traction, flow, _ = ref.project(law, jump, force, target[:, None, :], count)
            jump = target
            force = traction[:, 0, :]
            slip = slip + flow[:, 0, :]
            recorded = np.asarray(row["traction"])
            assert recorded.shape == (n, 3)
            worst[0] = np.maximum(worst[0], np.max(abs(force[:n] - recorded)))
            worst[1] = np.maximum(worst[1], row["relative_force"])
            if t * 64 == int(t * 64):
                np.testing.assert_array_equal(row["slip"], native["slip"][anchor])
                np.testing.assert_array_equal(
                    row["integral"], native["signed_area_integral"][anchor]
                )
                worst[2] = np.maximum(worst[2], np.max(abs(slip[n:] - row["slip"])))
                worst[3] = np.maximum(
                    worst[3], np.max(abs(active.area @ slip[:n] - row["integral"]))
                )
                anchor += 1
    assert anchor == 448 and np.isfinite(worst).all()
    assert worst[0] < 1e-8 and worst[1] < 1e-10 and max(worst[2:]) < 1e-13, worst
    assert sha(path / "steps.jsonl") == meta["steps_sha256"]
    assert sha(path / "operators.json") == meta["operators_sha256"]
    return dict(
        order=order,
        steps_sha256=meta["steps_sha256"],
        active_point_partitions=partitions,
        increments=len(clock),
        observations=anchor,
        points=n,
        max_traction_difference_kpa=worst[0],
        maximum_relative_condensed_force=worst[1],
        max_slip_difference_m=worst[2],
        max_signed_area_integral_difference_m3=worst[3],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser()
    cli.add_argument("folder", type=Path)
    cli.add_argument("solver", type=Path)
    cli.add_argument("order", type=int, choices=SINGLE_ORDERS)
    cli.add_argument("--rule", choices=rules.RULES, default="duffy")
    args = cli.parse_args()
    report = replay(args.folder, args.order, args.solver, args.rule)
    with (args.folder / f"q{args.order}" / "material.json").open(
        "x", newline="\n"
    ) as f:
        print(json.dumps(report, indent=2, allow_nan=False), file=f)
    print(report)
