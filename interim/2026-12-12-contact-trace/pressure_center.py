"""Bound the effective normal center of pressure from every saved P8 gap."""

import argparse
import json
from pathlib import Path

import numpy as np
from normal_opening import ALPHA, DEPTH, FACES, ROUND_M, integrate
from opening_history import HASHES, NAMES, P8, chain, geometry, replay, table


def center(bounds):
    """Divide nonnegative planar first moments by positive force, or abstain."""
    low, high = bounds[2:4]
    if not 0 <= low <= high or not np.isfinite(bounds).all():
        raise ValueError("invalid contact volume")
    if low == 0:
        return None
    result = bounds[4:].reshape(2, 2) / [high, low]
    result[:, 1] = np.minimum(1.0, result[:, 1])
    if not np.all((0 <= result[:, 0]) & (result[:, 0] <= result[:, 1])):
        raise ValueError("invalid center")
    return result


def distance(rect, point):
    a, b = rect.T
    near = np.linalg.norm(point - np.clip(point, a, b))
    far = np.linalg.norm(np.maximum(abs(point - a), abs(point - b)))
    return float(near), float(far)


def compute(side, g):
    hashes, clock, coeff, normal, error, kn = replay(side, g)
    blocks, _ = chain.face.base.prev.geometry(P8 / side)
    for (ids, *_), vertices in zip(blocks, FACES, strict=True):
        for face in ids:
            np.testing.assert_allclose(
                g.nodes[face, :2], ALPHA @ vertices / 4, rtol=0, atol=1e-14
            )
    # Signed quartic times a linear coordinate is integrated independently
    # at Q6. Its first moments must agree with the difference of the two
    # clipped fields. Work with compression positive throughout.
    xy = g.positions[:, :2]
    q_signed = (-normal * g.area) @ xy
    q_contact = np.maximum(-normal, 0) * g.area
    q_forces = q_contact.sum(axis=1)
    q_moments = q_contact @ xy
    rows = []
    closed = opened = 0
    for i, patch in enumerate(coeff):
        pressure = integrate(-patch, moments=True)
        gap = integrate(patch, moments=True)
        low, high = pressure[4:].reshape(2, 2).T
        g_low, g_high = gap[4:].reshape(2, 2).T
        assert np.all(low - g_high - ROUND_M <= q_signed[i])
        assert np.all(high - g_low + ROUND_M >= q_signed[i])
        assert gap[0] + pressure[0] <= 1 + 1e-13 and gap[1] + pressure[1] >= 1 - 1e-13
        rect = center(pressure)
        force = q_forces[i]
        if gap[0] == 1:
            assert force == 0 and pressure[3] == 0 and rect is None
            opened += 1
            continue
        if gap[1] == 0:
            assert force > 0 and rect is not None
            assert distance(rect, q_moments[i] / force)[0] <= 1e-12
            closed += 1
            continue
        assert 0 < gap[0] <= gap[1] < 1 and rect is not None
        q = q_moments[i] / force if force > 0 else None
        near, far = distance(rect, q) if q is not None else (None, None)
        rows.append(
            {
                "side": side,
                "step": i + 1,
                "stage": NAMES[int(clock[i, 0])],
                "progress": float(clock[i, 1]),
                "anchor": bool((clock[i, 1] * 64) % 1 == 0),
                "contact_min_kn": float(pressure[2] * kn),
                "contact_max_kn": float(pressure[3] * kn),
                "q6_contact_kn": float(force * kn),
                "x_min_m": float(rect[0, 0]),
                "x_max_m": float(rect[0, 1]),
                "y_min_m": float(rect[1, 0]),
                "y_max_m": float(rect[1, 1]),
                "q6_x_m": float(q[0]) if q is not None else None,
                "q6_y_m": float(q[1]) if q is not None else None,
                "distance_min_m": near,
                "distance_max_m": far,
            }
        )
    assert len(rows) + closed + opened == len(clock)
    comparable = [r for r in rows if r["distance_min_m"] is not None]
    missing = [r for r in rows if r["distance_min_m"] is None]
    anchors = [r for r in comparable if r["anchor"]]

    def worst(samples):
        lower = max(samples, key=lambda r: r["distance_min_m"])
        upper = max(samples, key=lambda r: r["distance_max_m"])
        return {
            "lower_step": lower["step"],
            "upper_step": upper["step"],
            "lower_m": lower["distance_min_m"],
            "upper_m": upper["distance_max_m"],
        }

    report = {
        "inputs": hashes,
        "accepted": len(clock),
        "max_trace_error_m": error,
        "all_open": opened,
        "all_closed": closed,
        "partial": len(rows),
        "comparable": len(comparable),
        "comparable_anchors": len(anchors),
        "q6_no_contact_steps": [r["step"] for r in missing],
        "largest_missed_contact": max(missing, key=lambda r: r["contact_min_kn"]),
        "largest_distance": worst(comparable),
        "largest_anchor_distance": worst(anchors),
        "largest_box_diagonal_m": max(
            float(np.hypot(r["x_max_m"] - r["x_min_m"], r["y_max_m"] - r["y_min_m"]))
            for r in rows
        ),
    }
    return report, rows


def render():
    if not __debug__:
        raise ValueError("enable assertions")
    g = geometry()
    data = {"depth": DEPTH, "round_m": ROUND_M}
    rows = []
    for side in HASHES:
        data[side], partial = compute(side, g)
        rows.extend(partial)
    return data, rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("table", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    paths = (args.report, args.table)
    if paths[0].resolve() == paths[1].resolve() or (
        not args.check and any(p.exists() for p in paths)
    ):
        raise ValueError("use two distinct new files")
    data, rows = render()
    contents = (
        json.dumps(data, indent=2, allow_nan=False) + "\n",
        table(rows, all_steps=True),
    )
    for path, content in zip(paths, contents, strict=True):
        if args.check:
            if path.read_bytes() != content.encode():
                raise ValueError("changed results " + str(path))
        else:
            with path.open("xb") as f:
                f.write(content.encode())
    for side in HASHES:
        print(side, data[side]["comparable"], data[side]["largest_distance"])
