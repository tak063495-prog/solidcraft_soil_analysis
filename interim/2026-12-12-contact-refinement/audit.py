"""Independent flat +z return map and full-space replay for the refined solves."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from compare_wet_joint_quadrature import (
    check_steps,
    references,
    require,
    validate_fields,
)
from refined import CLOCK_SHA, ROOT, TILES, arrays, ref, surface

ACTIVE = 10640
WIDTH = 5e-5


def material(start, end, tau, count):
    """The 2-D tangential return is computed in displacement units.

    This is specific to the water column. Use gap ratios on a crossing and
    subtract the increment of elastic displacement from the closed increment.
    """
    elastic = tau / 2e5
    slip = np.zeros_like(elastic)
    status = np.zeros(len(start), dtype=int)
    step = (end - start) / count[:, None]
    for part in range(int(count.max())):
        live = count > part
        a = start[:, 2] + part * step[:, 2]
        b = np.where(count == part + 1, end[:, 2], a + step[:, 2])
        closed = np.minimum(a, b) <= 0
        fraction = (closed & live).astype(float)
        cross = closed & (np.maximum(a, b) > 0) & live
        fraction[cross] = -np.minimum(a[cross], b[cross]) / abs(a[cross] - b[cross])
        trial = elastic + fraction[:, None] * step[:, :2]
        length = np.hypot(trial[:, 0], trial[:, 1])
        limit = 1.5 * np.maximum(0.0, -b)
        sliding = length > limit
        mask = sliding & live
        updated = trial.copy()
        updated[mask] *= (limit[mask] / length[mask])[:, None]
        slip += trial - updated
        elastic = updated
        status[live] = np.where(b[live] > 0, 0, 1 + sliding[live])
    q = np.column_stack((elastic * 2e5, 1e6 * np.minimum(end[:, 2], 0.0)))
    return q, slip, status


def read(folder, sign, base, clock, refinements=1):
    require(refinements in (1, 2), "invalid refinement count")
    number = ACTIVE * 4 ** (refinements - 1)
    meta = json.loads((folder / "cost.json").read_bytes())
    require(
        meta["sign"] == sign
        and meta["tiles_sha256"] == TILES[sign]
        and meta["clock_sha256"] == CLOCK_SHA
        and meta["active_points"] == number
        and meta["steps"] == 4156
        and meta["observations"] == 448,
        "refined setup changed",
    )
    digests = meta["files"]
    steps = arrays(folder / "steps.npz", digests["steps.npz"])["increments"]
    require(
        steps.shape == (4156, 8) and np.isfinite(steps).all(),
        "invalid increment record",
    )
    part = steps[:, 6]
    require(part.min() >= number and (part == np.floor(part)).all(), "partition count")
    maxima = dict(
        zip(
            ("max_force", "max_linear", "max_bulk_yield"),
            steps[:, 2:5].max(axis=0).tolist(),
            strict=True,
        )
    )
    check_steps(steps[:, :6], clock, maxima)
    fields = arrays(folder / "principal.npz", digests["principal.npz"])
    validate_fields(fields, base)
    s = fields["status"]
    require(s.shape == (448, 72) and np.isin(s, [0, 1, 2]).all(), "invalid status")
    return meta, steps, fields, maxima


def replay(folder, sign, refinements=1):
    base, clock, _ = references()
    meta, steps, fields, maxima = read(folder, sign, base, clock, refinements)
    number = meta["active_points"]
    hist = arrays(folder / "kinematics.npz", meta["files"]["kinematics.npz"])
    np.testing.assert_array_equal(
        hist["clock"], np.column_stack((clock, np.full(len(clock), WIDTH)))
    )
    require(
        hist["u"].shape == (4156, 750) and np.isfinite(hist["u"]).all(),
        "displacement shape",
    )
    inputs = [
        json.loads((ROOT / "examples" / (name + ".json")).read_bytes())
        for name in (
            "joint-water-column-tet10-mesh",
            "ground-joint-water-mc",
            "stages-joint-water-cycle",
        )
    ]
    g = surface(sign, refinements)
    common = ref.geometry(*inputs, 4, 6)
    for geom in (g, common):
        for k, v in [
            ("normal", [0.0, 0.0, 1.0]),
            ("kt", 2e5),
            ("kn", 1e6),
            ("mu", 0.3),
        ]:
            values = getattr(geom.system, k)
            np.testing.assert_array_equal(values, np.broadcast_to(v, values.shape))
    np.testing.assert_array_equal(common.positions, fields["position"])
    np.testing.assert_array_equal(common.area, fields["weight"])
    np.testing.assert_array_equal(common.parents, fields["parent"])
    c = np.vstack([g.scalar_c, common.scalar_c])
    used = np.any(c != 0, axis=0)
    c = np.ascontiguousarray(c[:, used])
    factors = [0.0, 0.0] + [s["target_factor"] for s in inputs[-1]["stages"]]
    free = np.isnan(g.constraint)
    tau = slip = np.zeros((len(c), 2))
    previous = np.zeros((len(c), 3))
    worst = np.zeros(4)
    ix = 0
    counts = np.zeros((7, 3), dtype=np.int64)
    for (phase, t), u, row in zip(clock, hist["u"], steps, strict=True):
        j = int(phase)
        factor = (1 - t) * factors[j] + t * factors[j + 1]
        np.testing.assert_allclose(
            u[~free], factor * g.constraint[~free], atol=1e-15, rtol=0
        )
        jump = c @ u.reshape(-1, 3)[used]
        n = np.maximum(
            1, np.ceil(np.linalg.norm(jump - previous, axis=1) / WIDTH)
        ).astype(int)
        require(n[:number].sum() == row[6], "changed substep partitions")
        q, ds, st = material(previous, jump, tau, n)
        counts[j] += np.bincount(st[:number], minlength=3)
        tau = q[:, :2]
        previous = jump
        slip = slip + ds
        # Full free coordinates, independent of interior condensation.
        load = (1 - t) * g.initial + t * g.load if j == 0 else g.load
        force = (g.k @ u + g.initial - load).reshape(-1, 3)
        force[used] += c[:number].T @ (g.area[:, None] * q[:number])
        balance = np.linalg.norm(force.ravel()[free]) / max(np.linalg.norm(load), 1.0)
        worst[:2] = np.maximum(worst[:2], [balance, abs(balance - row[2])])
        if t * 64 == int(t * 64):
            np.testing.assert_array_equal(st[number:], fields["status"][ix])
            passive = np.column_stack([slip[number:], np.zeros(72)])
            signed = np.r_[g.area @ slip[:number], 0.0]
            worst[2:] = np.maximum(
                worst[2:],
                [
                    np.max(abs(passive - fields["slip"][ix])),
                    np.max(abs(signed - fields["signed_area_integral"][ix])),
                ],
            )
            ix += 1
    require(
        ix == 448 and np.all(worst < [1e-10, 1e-12, 1e-13, 1e-13]),
        f"replay differences: {worst}",
    )
    return {
        "sign": sign,
        "files": meta["files"],
        "solver": maxima,
        "active_substeps": int(steps[:, 6].sum()),
        "minimum_endpoint_flow_work": float(steps[:, 7].min()),
        "observations": ix,
        "active_open_stick_slip": counts.tolist(),
        "max_replayed_force": worst[0],
        "max_force_difference": worst[1],
        "max_slip_error_m": worst[2],
        "max_signed_integral_error_m3": worst[3],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("sign", choices=TILES)
    cli.add_argument("--refinements", type=int, choices=(1, 2), default=1)
    args = cli.parse_args()
    record = replay(args.folder, args.sign, args.refinements)
    with (args.folder / "audit.json").open("x", newline="\n") as out:
        print(json.dumps(record, indent=2, allow_nan=False), file=out)
    print(record)
