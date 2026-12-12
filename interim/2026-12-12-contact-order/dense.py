"""Replay at 2,912 band-conforming witnesses without influencing equilibrium."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "interim/2026-11-26-remaining-p8")]
from compare_wet_joint_quadrature import ORDERS, P8, sha, references, read_level
from physical_bands import band_geometry, p6, masks

KINEMATICS = {
    "plus": "cd215d565e232e7a2fa24a25f88ccff896c5505f11c0e964e6774785319aaa7f",
    "minus": "b46cb71018227a4febf2bfb431e5418f2bf05357c7207d4954188e80d4e7eeb2",
}


def reference_rows(sign, cols, clock):
    path = P8 / sign / "kinematics.npz"
    assert sha(path) == KINEMATICS[sign]
    with np.load(path, allow_pickle=False) as saved:
        u = saved["u"]
        np.testing.assert_array_equal(saved["clock"][:, :2], clock)
        np.testing.assert_array_equal(saved["clock"][:, 2], 5e-5)
    assert u.shape == (4156, 750)
    for row in u:
        yield row.reshape(-1, 3)[cols]


def native_rows(folder, order, clock, base):
    meta, _ = read_level(folder, order, clock, base)
    path = folder / f"raw-{order}" / "steps.jsonl"
    assert sha(path) == meta["steps_sha256"]
    with path.open() as stream:
        for line, (phase, t) in zip(stream, clock, strict=True):
            record = json.loads(line)
            assert (record["phase"], record["t"]) == (phase, t)
            yield np.asarray(record["x"]).reshape(-1, 3)


def replay(g, op, clock, rows):
    jump = traction = flow = np.zeros_like(g.positions)
    for (phase, t), x in zip(clock, rows, strict=True):
        target = op @ x
        count = np.maximum(
            1, np.ceil(np.linalg.norm(target - jump, axis=1) / 5e-5)
        ).astype(int)
        q, delta, _ = p6.face.ref.project(
            g.system, jump, traction, target[:, None, :], count
        )
        jump, traction = target, q[:, 0]
        flow = flow + delta[:, 0]
        yield flow


def ratio(sums):
    err, norm = map(float, sums)
    assert np.isfinite([err, norm]).all() and err >= 0 and norm > 0
    return dict(
        error_squared=err, reference_squared=norm, relative=float(np.sqrt(err / norm))
    )


def run(folder):
    g = band_geometry()
    regions = masks(g.positions)
    with np.load(P8 / "physical-band-integrals.npz", allow_pickle=False) as saved:
        for key, v in [
            ("position", g.positions),
            ("area", g.area),
            ("parent", g.parents),
        ]:
            np.testing.assert_allclose(saved[key], v, rtol=0, atol=2e-15)
        old = {k: saved[k] for k in ("native_all", "plus_all", "minus_all")}
    original = json.loads((P8 / "physical-bands.json").read_text())
    cols = np.any(g.scalar_c != 0, axis=0)
    op = np.ascontiguousarray(g.scalar_c[:, cols])
    assert op.shape[0] == 2912
    base, clock, _ = references()
    names = ["plus", "minus"] + [f"q{q}" for q in ORDERS]
    paths = [reference_rows(s, cols, clock) for s in names[:2]]
    paths.extend(native_rows(folder, q, clock, base) for q in ORDERS)
    pairs = [(s, f"q{q}") for s in names[:2] for q in ORDERS] + [
        ("minus", "plus"),
        ("q32", "q24"),
    ]
    # First 448 equally weighted anchors on each spatial band. Separately
    # integrate squared spatial differences over all 4,156 increment widths.
    weights = np.vstack([g.area * mask for mask in regions.values()])
    sums = {pair: np.zeros((len(weights), 2)) for pair in pairs}
    times = {pair: np.zeros((7, 2)) for pair in pairs}
    width_sum = np.zeros(7)
    anchor = 0
    last = 0.0
    for i, ((phase, t), rows) in enumerate(
        zip(
            clock,
            zip(*(replay(g, op, clock, r) for r in paths), strict=True),
            strict=True,
        )
    ):
        fields = dict(zip(names, rows, strict=True))
        width = t - last
        assert width > 0
        last = 0.0 if t == 1 else t
        width_sum[int(phase)] += width
        sample = t * 64 == int(t * 64)
        if sample:
            for key, name in [
                ("native_all", "q10"),
                ("plus_all", "plus"),
                ("minus_all", "minus"),
            ]:
                np.testing.assert_allclose(
                    g.area @ fields[name], old[key][anchor], rtol=0, atol=2e-15
                )
            anchor += 1
        for key in pairs:
            b, a = map(fields.__getitem__, key)
            terms = np.column_stack([((a - b) ** 2).sum(axis=1), (b**2).sum(axis=1)])
            times[key][int(phase)] += width * (g.area @ terms)
            if sample:
                sums[key] += weights @ terms
        if (i + 1) % 512 == 0:
            print(i + 1, flush=True)
    assert anchor == 448
    np.testing.assert_allclose(width_sum, 1.0, rtol=0, atol=1e-14)
    report = {}
    for key in pairs:
        b, a = key
        row = {
            label: ratio(value) for label, value in zip(regions, sums[key], strict=True)
        }
        if a == "q10":
            for region in regions:
                np.testing.assert_allclose(
                    row[region]["relative"],
                    original[b][region]["slip"]["relative"],
                    rtol=1e-8,
                    atol=1e-13,
                )
        report[f"{a}_vs_{b}"] = dict(
            anchors=row,
            all_steps_weighted=ratio(times[key].sum(axis=0)),
            by_stage_squared=times[key].tolist(),
        )
    return dict(
        points=2912,
        steps=4156,
        anchors=448,
        kinematics_sha256=KINEMATICS,
        comparisons=report,
        continuum_certified=False,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser()
    cli.add_argument("folder", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    data = run(args.folder)
    with args.output.open("x", newline="\n") as f:
        print(json.dumps(data, indent=2, allow_nan=False), file=f)
