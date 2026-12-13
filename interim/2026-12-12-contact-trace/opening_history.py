"""Replay opening area, void volume and normal reaction on every P8 accepted state."""

import argparse
import csv
import io
import json
from pathlib import Path

import numpy as np
from normal_opening import DEPTH, ROUND_M, integrate, operators
from pair_distance import P8, chain
from resultant import digest
from spatial import quadrature

HASHES = {
    "plus": (
        "cd215d565e232e7a2fa24a25f88ccff896c5505f11c0e964e6774785319aaa7f",
        "518e13a45fa0033b1e5f0dc5e15a4088fe681e9ec5e12e80fc39944a9cb96b58",
        "03d21a1aecd1f6d1cee009548179194f9d1684aa298e7e7e76e727a0e56de0e3",
    ),
    "minus": (
        "b46cb71018227a4febf2bfb431e5418f2bf05357c7207d4954188e80d4e7eeb2",
        "557f118fff72b99a5d3c83a5ddadf52924ca88f75720f6d27e0ca77a75aa7313",
        "c4379c9dd5930d98a27ee32c4e8079a8c1704e43dce7ce5c7064ce80c3a1524d",
    ),
}
NAMES = ("geostatic", "shear", "open", "recontact", "reverse", "reload", "return")
FILES = ("kinematics.npz", "tiles.json", "principal.npz")


def geometry():
    ref = chain.face.base.prev.p6.face.ref
    inputs = [
        json.loads((ref.ROOT / "examples" / (name + ".json")).read_bytes())
        for name in (
            "joint-water-column-tet10-mesh",
            "ground-joint-water-mc",
            "stages-joint-water-cycle",
        )
    ]
    return ref.geometry(*inputs, 4, 6)


def replay(side, g):
    folder = P8 / side
    hashes = {name: digest(folder / name) for name in FILES}
    assert tuple(hashes.values()) == HASHES[side]
    blocks, law = chain.face.base.prev.geometry(folder)
    kn = law["normal_stiffness_kpa_m"]
    assert len(blocks) == 2 and kn == 1e6
    with np.load(folder / "kinematics.npz", allow_pickle=False) as data:
        clock = data["clock"]
        u = data["u"].reshape(4156, 250, 3)
    assert np.isfinite(u).all() and np.max(abs(u)) < 0.1 and clock.shape == (4156, 3)
    assert np.array_equal(
        clock[:, 0], np.repeat(np.arange(7), [512, 512, 512, 512, 1024, 572, 512])
    )
    anchors = np.flatnonzero((clock[:, 1] * 64) % 1 == 0)
    np.testing.assert_array_equal(clock[anchors, 1], np.tile(np.arange(1, 65) / 64, 7))
    root, _ = operators()
    jump = np.stack(
        [
            sign * (u[:, ids[1], 2] - u[:, ids[0], 2])
            for ids, _, _, _, _, sign in blocks
        ],
        axis=1,
    )
    coeff = jump @ root.T
    weights, _, basis = quadrature(6)
    normal = (u[:, :, 2] @ g.scalar_c.T) * g.system.normal[:, 2]
    assert np.min(abs(normal)) > ROUND_M
    error = float(np.max(abs((coeff @ basis.T).reshape(normal.shape) - normal)))
    assert error <= ROUND_M
    np.testing.assert_allclose(g.area, np.tile(weights / 2, 2), atol=1e-15, rtol=0)
    with np.load(folder / "principal.npz", allow_pickle=False) as principal:
        np.testing.assert_array_equal(principal["position"], g.positions)
        np.testing.assert_array_equal(principal["weight"], g.area)
        np.testing.assert_array_equal(principal["status"] == 0, normal[anchors] > 0)
    return hashes, clock, coeff, normal, error, kn


def states(side, clock, coeff, normal, weights, kn):
    # Reverse the sign and integrate again to check the signed mean and the
    # complementary contact area independently of the positive-part formula.
    q_area = (normal > 0) @ weights
    q_volume = np.maximum(0.0, normal) @ weights
    q_force = np.maximum(0.0, -normal) @ weights * kn
    signed = coeff.mean(axis=(1, 2))
    np.testing.assert_allclose(signed, normal @ weights, atol=ROUND_M, rtol=0)
    for i, patch in enumerate(coeff):
        lo, hi, v, w = integrate(patch)
        a, b, x, y = integrate(-patch)
        assert 0 <= lo <= hi <= 1 and 0 <= v <= w and 0 <= x <= y
        assert lo + a <= 1 + 1e-13 and hi + b >= 1 - 1e-13
        assert v - y <= signed[i] + ROUND_M and w - x >= signed[i] - ROUND_M
        yield {
            "side": side,
            "step": i + 1,
            "stage": NAMES[int(clock[i, 0])],
            "progress": float(clock[i, 1]),
            "anchor": bool((clock[i, 1] * 64) % 1 == 0),
            "open_min_m2": float(lo),
            "open_max_m2": float(hi),
            "volume_min_m3": float(v),
            "volume_max_m3": float(w),
            "contact_min_kn": float(kn * x),
            "contact_max_kn": float(kn * y),
            "probes": int((normal[i] > 0).sum()),
            "q6_open_m2": float(q_area[i]),
            "q6_volume_m3": float(q_volume[i]),
            "q6_contact_kn": float(q_force[i]),
        }


def summary(rows):
    assert len(rows) == 4156 and sum(r["anchor"] for r in rows) == 448
    partial = [r for r in rows if r["open_min_m2"] > 0 and r["open_max_m2"] < 1]
    assert all(
        r["open_min_m2"] == 1
        or r["open_max_m2"] == 0
        or 0 < r["open_min_m2"] <= r["open_max_m2"] < 1
        for r in rows
    )

    def errors(row):
        v = row["q6_open_m2"]
        lo = row["open_min_m2"]
        hi = row["open_max_m2"]
        return max(0.0, lo - v, v - hi), max(abs(lo - v), abs(hi - v))

    stages = {}
    for stage in NAMES:
        part = [r for r in partial if r["stage"] == stage]
        if not part:
            continue
        stages[stage] = {
            "partial": len(part),
            "first": part[0]["step"],
            "last": part[-1]["step"],
            "missed_open": [r["step"] for r in part if r["probes"] == 0],
            "missed_contact": [r["step"] for r in part if r["probes"] == 72],
            "largest_error_step": max(part, key=lambda r: errors(r)[0])["step"],
        }
    return {
        "accepted": len(rows),
        "anchor_status_checks": 448 * 72,
        "partial": len(partial),
        "partial_anchors": sum(r["anchor"] for r in partial),
        "stages": stages,
        "max_area_width_m2": max(r["open_max_m2"] - r["open_min_m2"] for r in rows),
        "max_volume_width_m3": max(
            r["volume_max_m3"] - r["volume_min_m3"] for r in rows
        ),
        "max_contact_width_kn": max(
            r["contact_max_kn"] - r["contact_min_kn"] for r in rows
        ),
        "max_q6_area_abs_error_m2": [max(errors(r)[i] for r in rows) for i in (0, 1)],
        "largest_missed_open": max(
            (r for r in partial if r["probes"] == 0),
            key=lambda r: r["open_min_m2"],
            default=None,
        ),
        "largest_missed_contact": min(
            (r for r in partial if r["probes"] == 72),
            key=lambda r: r["open_max_m2"],
            default=None,
        ),
    }


def render():
    if not __debug__:
        raise ValueError("enable assertions")
    report = {"depth": DEPTH, "round_m": ROUND_M}
    g = geometry()
    ledger = []
    first = None
    for side in HASHES:
        hashes, clock, coeff, normal, error, kn = replay(side, g)
        if first is None:
            first = clock
        else:
            np.testing.assert_array_equal(clock, first)
        rows = list(states(side, clock, coeff, normal, g.area, kn))
        report[side] = {
            "inputs": hashes,
            "max_q6_trace_check_m": error,
            **summary(rows),
        }
        ledger.extend(rows)
    return report, ledger


def table(rows, *, all_steps=False):
    buf = io.StringIO()
    out = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    out.writeheader()
    for row in rows:
        if all_steps or (row["open_min_m2"] > 0 and row["open_max_m2"] < 1):
            out.writerow(row)
    return buf.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("table", type=Path)
    parser.add_argument("--all-steps", action="store_true")
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args()
    data, rows = render()
    contents = (
        json.dumps(data, indent=2, allow_nan=False) + "\n",
        table(rows, all_steps=options.all_steps),
    )
    paths = (options.report, options.table)
    if not options.check and (
        paths[0].resolve() == paths[1].resolve() or any(p.exists() for p in paths)
    ):
        raise ValueError("choose two new files")
    for path, content in zip(paths, contents, strict=True):
        if options.check:
            assert path.read_bytes() == content.encode("utf8"), path
        else:
            with path.open("x", encoding="utf8", newline="\n") as f:
                f.write(content)
    for side in HASHES:
        print(
            side,
            data[side]["accepted"],
            data[side]["partial"],
            data[side]["max_q6_area_abs_error_m2"],
        )
