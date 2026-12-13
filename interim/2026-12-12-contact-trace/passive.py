"""Bound the common 72 passive slips and compare finite quadratures per coordinate."""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from local_history import CASES, HERE, verify
from resultant import digest, distance
from trace_bound import chain

sys.path.insert(0, str(HERE.parents[1] / "tools"))
import compare_wet_joint_quadrature as study
import run_wet_joint_quadrature as driver

ORDERS = HERE.with_name("2026-12-13-contact-orders")
PRIOR = HERE.with_name("2026-12-12-contact-order")


def project(jump, slip, old_radius, trace_radius, ratio):
    # Compression is negative in these coordinates. In the closed regime, slip
    # increment is (I-P_disk)(jump_t - slip), in metres.
    assert np.all(jump[:, 2] + trace_radius < 0)
    trial = jump[:, :2] - slip
    length = np.linalg.norm(trial, axis=1)
    limit = -ratio * jump[:, 2]
    assert ratio > 0 and np.all(trace_radius >= 0) and np.all(old_radius >= 0)
    change = (
        trial * (np.maximum(0.0, length - limit) / np.maximum(length, 1e-100))[:, None]
    )
    # Stick is guaranteed over the entire uncertainty set. In that case the
    # old slip and its radius carry over without any new rounding error.
    spread = old_radius + math.hypot(1, ratio) * trace_radius + 1e-14
    stick = length + spread < limit
    assert np.all(change[stick] == 0)
    return slip + change, np.where(stick, old_radius, spread * (1 + 1e-12))


def norm_bounds(values, radius, weights):
    assert len(values) == len(weights) == len(radius) and np.all(weights > 0)
    assert np.all(radius >= 0)
    d = np.linalg.norm(values, axis=1)
    return (
        float(np.linalg.norm(np.sqrt(weights) * np.maximum(0.0, d - radius))),
        float(np.linalg.norm(np.sqrt(weights) * (d + radius))),
    )


def compare(center, radius, weights, reference):
    lo, hi = norm_bounds(center, radius, weights)
    dl, dh = norm_bounds(center - reference, radius, weights)
    return {
        "distance_min_m2": dl,
        "distance_max_m2": dh,
        "relative_min": dl / hi if hi else None,
        "relative_max": dh / lo if lo else None,
    }


def levels(base, clock):
    names = {}
    hashes = {}
    for q in study.SINGLE_ORDERS:
        folder = ORDERS if q <= 16 else PRIOR
        meta, fields = study.read_level(folder, q, clock, base)
        study.check_material(
            json.loads((folder / f"q{q}/material.json").read_bytes()), meta
        )
        names[f"Q{q}"] = fields
        hashes[f"Q{q}"] = meta["principal_sha256"]
    for second in (False, True):
        refs = driver.refined_references(base, second=second)
        expected = driver.SECOND_SHA if second else driver.REFINED_SHA
        for sign, ref in refs.items():
            name = f"{sign}-" + ("42560" if second else "10640")
            names[name] = ref
            hashes[name] = expected[sign]
    return names, hashes


def report(label):
    if not __debug__:
        raise ValueError("assertions required")
    base, clock, refs = study.references()
    series, hashes = levels(base, clock)
    local = HERE / f"{label}-local.json"
    result_path = HERE / f"{label}-resultant.json"
    work = json.loads(result_path.read_bytes())
    assert work["local_sha256"] == digest(local) and work["case"] == label
    history = verify(json.loads(local.read_bytes()))
    sign = label.split("-")[0]
    series["shifted"] = refs[sign]
    hashes["shifted"] = study.SHIFT_SHA[sign]
    _, reducers, _, law, data = chain.face.setup(sign)
    g = reducers[0].g
    assert np.array_equal(clock, data["clock"][:, :2])
    for name, value in (
        ("position", g.positions),
        ("weight", g.area),
        ("parent", g.parents),
    ):
        np.testing.assert_array_equal(value, base[name])
    with np.load(HERE / f"{label}-hinge.npz", allow_pickle=False) as f:
        u = f["u"]
    scale = (
        law["friction_coefficient"]
        * law["normal_stiffness_kpa_m"]
        / law["tangential_stiffness_kpa_m"]
    )
    assert scale == 1.5
    weights = g.area
    gain = np.linalg.norm(g.scalar_c, axis=1) * (1 + 1e-11)
    assert gain.shape == (72,) and np.all(gain > 0)
    slip = np.zeros((72, 2))
    radius = np.zeros(72)
    fixed = slip.copy()
    fixed_radius = radius.copy()
    sampled = np.flatnonzero((clock[:, 1] * 64) % 1 == 0) + 1
    assert len(sampled) == 448
    out = []
    initial = None
    support = []
    max_replay = 0.0
    for row, v, aux in zip(history, u, work["rows"], strict=True):
        step = row["step"]
        assert aux["step"] == step
        jump = g.scalar_c @ v.reshape(-1, 3)
        slip, radius = project(
            jump, slip, radius, gain * row["local_radius_m"] + 1e-14, scale
        )
        saved = g.scalar_c @ data["u"][step - 1].reshape(-1, 3)
        fixed, fixed_radius = project(
            saved, fixed, fixed_radius, np.zeros_like(gain), scale
        )
        norms = np.linalg.norm(slip, axis=1)
        active = int(np.sum(norms > radius))
        support.append(
            {
                "step": step,
                "positive_min": active,
                "positive_max": int(np.sum(norms + radius > 0)),
            }
        )
        if active and initial is None:
            initial = step
        if step not in sampled:
            continue
        (j,) = np.flatnonzero(sampled == step)
        assert aux["comparison_coordinate"] == j + 1
        replay = float(np.max(abs(fixed - refs[sign]["slip"][j, :, :2])))
        max_replay = max(max_replay, replay)
        assert replay <= 1e-14
        comparisons = {}
        for name, other in series.items():
            reference = other["slip"][j]
            integral = other["signed_area_integral"][j]
            assert np.all(reference[:, 2] == 0) and integral[2] == 0
            z = aux["optimized"]
            comparisons[name] = {
                "field": compare(slip, radius, weights, reference[:, :2]),
                "integral": distance(
                    np.array(z["center_m3"]), z["radius_m3"], integral[:2]
                ),
            }
        lo, hi = norm_bounds(slip, radius, weights)
        out.append(
            {
                "step": step,
                "coordinate": int(j) + 1,
                "positive_min": active,
                "positive_max": int(np.sum(norms + radius > 0)),
                "norm_min_m2": lo,
                "norm_max_m2": hi,
                "comparisons": comparisons,
            }
        )
    return {
        "case": label,
        "local_sha256": digest(local),
        "resultant_sha256": digest(result_path),
        "fields_sha256": hashes,
        "first_nonzero_lower": initial,
        "support": support,
        "max_shifted_replay_m": max_replay,
        "coordinates": out,
        "full_history_relative_upper": None,
        "passed": False,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", choices=CASES)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    record = report(args.case)
    with args.output.open("x", encoding="utf8", newline="\n") as out:
        print(json.dumps(record, indent=2, allow_nan=False), file=out)
    print(args.case, record["first_nonzero_lower"], record["max_shifted_replay_m"])
