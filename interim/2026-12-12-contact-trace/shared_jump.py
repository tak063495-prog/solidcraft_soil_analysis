"""Exploit the same displacement perturbation in the coefficient and Duffy rules at 830."""

import argparse
import json
import math
from pathlib import Path

import map_data
import numpy as np
from coefficient_gap import JOINT, PAD
from onset import controls, integrate
from slip_area import CASES, HERE, RATIO, ROUND_M, classify, digest, patches
from spatial import LIMIT, LOCAL_ORDER, quadrature, zero_history

ONSET = "a1070591e1357d799a6b85884921a508c057b63e7d1cf960d315d053580f6df3"
LEVELS = (4, 5, 6, 7, 8)


def first(jump, radius):
    """Nominal slip, local derivative and a remainder for an entire 3D jump ball.

    This map requires zero old slip, including at perturbed displacements.
    """
    assert jump.shape == (len(radius), 3) and radius.ndim == 1
    assert np.isfinite(jump).all() and np.all(radius >= 0)
    assert np.all(jump[:, 2] + radius < 0)
    t = jump[:, :2]
    a = -RATIO * jump[:, 2]
    length = np.linalg.norm(t, axis=1)
    margin = JOINT * radius + ROUND_M
    slide = length > a + margin
    stick = length < a - margin
    switch = ~(slide | stick)
    value = t * (np.maximum(0.0, length - a) / np.maximum(length, 1e-100))[:, None]
    jac = np.zeros((len(t), 2, 3))
    # When the branch could change, bound the complete increment perturbation.
    residual = np.where(switch, margin, 0.0)
    if slide.any():
        l = length[slide]
        u = t[slide] / l[:, None]
        ratio = a[slide] / l
        jac[slide, :, :2] = (1 - ratio)[:, None, None] * np.eye(2) + ratio[
            :, None, None
        ] * u[:, :, None] * u[:, None, :]
        jac[slide, :, 2] = RATIO * u
        h = radius[slide]
        assert np.all(h < l)
        axial = (a[slide] + RATIO * h) * (h / l) ** 2
        transverse = (ratio + RATIO) * h * h / (l - h)
        residual[slide] = np.hypot(axial, transverse) + ROUND_M
    return value, jac, residual * PAD, switch


class Integral:
    def __init__(self, jumps, radius):
        self.jumps = jumps
        self.radius = radius
        self.center = np.zeros(2)
        self.rows = np.zeros((2, 2, 15, 3))
        self.residual = 0.0
        self.count = 0
        self.switch = 0

    def add(self, face, trace, weights):
        assert trace.shape == (len(weights), 15) and np.all(weights > 0)
        radius = (
            math.sqrt(2) * np.linalg.norm(trace, axis=1) * self.radius * PAD + ROUND_M
        )
        value, jac, bound, switch = first(trace @ self.jumps[face], radius)
        self.center += weights @ value
        self.rows[face] += np.einsum(
            "i,ijk,il->jlk", weights, jac, trace, optimize=True
        )
        self.residual += float(weights @ bound)
        self.count += len(weights)
        self.switch += int(switch.sum())

    def coefficients(self, face, basis, unit):
        self.add(face, basis.reshape(-1, 15), np.full(len(basis) * 15, unit / 15))


def rule(jumps, radii, depth):
    """Use exactly the same physical points and zero-history exclusions as D4/D6/D8."""
    assert depth in LEVELS
    weights, _, bern = quadrature(LOCAL_ORDER)
    out = Integral(jumps[-1], radii[-1])
    root, children = patches()
    skipped = 0.0
    for face, path in enumerate(jumps.transpose(1, 0, 2, 3)):
        basis = root
        for level in range(depth + 1):
            area = 0.5 / 4**level
            inside, outside, closed = classify(basis, path[-1], radii[-1])
            zero = zero_history(basis, path, radii, inside)
            skipped += area * int(zero.sum())
            if level == depth:
                assert np.all(closed)
            needed = ~zero if level == depth else outside
            if needed.any():
                rows = (bern @ basis[needed]).reshape(-1, 15)
                out.add(face, rows, area * np.tile(weights, needed.sum()))
            remaining = ~(zero | needed)
            if not remaining.any():
                break
            basis = (children @ basis[remaining, None]).reshape(-1, 15, 15)
    return out, skipped


def propagated(rows, radius):
    # A node may belong to both faces. Bound each face separately then sum.
    return float(
        math.sqrt(2) * radius * sum(np.linalg.norm(face) for face in rows) * PAD
    )


def compare(disk, ref, other):
    assert ref.radius == other.radius and disk["lower_m3"] > 0
    offset = float(np.linalg.norm(other.center - ref.center))
    coupled = propagated(other.rows - ref.rows, ref.radius)
    separate = propagated(other.rows, ref.radius) + propagated(ref.rows, ref.radius)
    assert coupled <= separate * PAD
    r = (coupled + ref.residual + other.residual + disk["gap_m3"]) * PAD
    # Guard the final reductions on the whole square metre in addition to
    # the per-coefficient rounding margins. No gain from exact cancellation.
    r += ROUND_M
    lower = disk["lower_m3"]
    upper = float(np.linalg.norm(disk["center_m3"]) + disk["radius_m3"])
    floor = max(0.0, offset - r) / upper
    ceiling = (offset + r) / lower
    return {
        "points": other.count,
        "switches": other.switch,
        "integral_m3": other.center.tolist(),
        "offset_m3": offset,
        "separate_m3": separate,
        "coupled_m3": coupled,
        "duffy_remainder_m3": other.residual,
        "error_radius_m3": r,
        "minimum": floor,
        "maximum": ceiling,
        "status": "within"
        if ceiling <= LIMIT
        else "above"
        if floor > LIMIT
        else "unresolved",
    }


def run():
    spatial, _ = controls()
    frames = json.loads(map_data.build())
    source = HERE / "onset.json"
    assert digest(source) == ONSET
    onset = json.loads(source.read_bytes())
    results = {}
    for case in CASES:
        data = [f for f in frames[case.split("-")[0]] if f["step"] <= 830]
        assert [f["step"] for f in data] == ([829, 830] if case == "minus" else [830])
        jumps = np.asarray([f["jump"] for f in data])
        radii = np.asarray([f["radius"] for f in data])
        if len(data) > 1:
            assert integrate(jumps[:-1], radii[:-1])["omitted_area_m2"] == 1
        ref = Integral(jumps[-1], radii[-1])
        disk = integrate(jumps, radii, on_leaf=ref.coefficients)
        assert disk == next(
            r["disk"] for r in onset["rows"] if r["case"] == case and r["step"] == 830
        )
        assert np.linalg.norm(ref.center - disk["center_m3"]) < 1e-22
        previous = next(
            r["rules"]
            for r in spatial["rows"]
            if r["case"] == case and r["step"] == 830
        )
        table = {}
        for d in LEVELS:
            key = f"D{d}"
            other, omitted = rule(jumps, radii, d)
            if key in previous:
                original = previous[key]
                assert (
                    other.count == original["points"]
                    and omitted == original["omitted_area_m2"]
                )
                assert np.linalg.norm(other.center - original["integral_m3"]) < 1e-22
            row = compare(disk, ref, other)
            row.update(original=key in previous, omitted_area_m2=omitted)
            table[key] = row
            print(case, key, other.count, row["minimum"], row["maximum"], row["status"])
        results[case] = {
            "coefficients": ref.count,
            "switches": ref.switch,
            "remainder_m3": ref.residual,
            "rules": table,
        }
    return {
        "onset_sha256": ONSET,
        "step": 830,
        "cases": results,
        "limit": LIMIT,
        "full_history_relative_upper": None,
        "passed": False,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = run()
    if args.check:
        assert result == json.loads(args.output.read_bytes())
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(result, indent=2, allow_nan=False), file=f)
