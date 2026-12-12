"""Compare native P4/N512 active rules to both retained P8 wet-column solves.

The finite comparison uses the two original ratios, unchanged. It does not
supply a continuum bound or certify the 10 nm displacement enclosure.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

import wet_contact_rules as rules

ROOT = Path(__file__).resolve().parents[1]
P3 = ROOT / "interim/2026-11-25-remaining-p3/c02/p4"
P8 = ROOT / "interim/2026-11-26-remaining-p8/c02"
LIMIT = 0.001
ORDERS = (10, 16, 24, 32)
# The original four-rule comparison stays fixed even when individual
# intermediate rules are solved to locate the onset of acceptable accuracy.
SINGLE_ORDERS = (10, 11, 12, 13, 14, 15, 16, 24, 32)
CLOCK_SHA = "cabc2cb85e942b5bb93d30fef0167a53f6f88e166e50ec05e3b98f9b3c0ea53c"
BASE_SHA = "275d522b80c03b4213d8630586a30be943ea5a047c3493e1e9598e55d7c6dea6"
SHIFT_SHA = {
    "plus": "03d21a1aecd1f6d1cee009548179194f9d1684aa298e7e7e76e727a0e56de0e3",
    "minus": "c4379c9dd5930d98a27ee32c4e8079a8c1704e43dce7ce5c7064ce80c3a1524d",
}
STEPS = [512, 512, 512, 512, 1024, 572, 512]


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def arrays(path, expected):
    require(sha(path) == expected, f"digest mismatch for {path}")
    with np.load(path, allow_pickle=False) as data:
        return {key: data[key] for key in data.files}


def validate_fields(data, base):
    for key, shape in (
        ("slip", (448, 72, 3)),
        ("signed_area_integral", (448, 3)),
        ("position", (72, 3)),
        ("weight", (72,)),
        ("parent", (72,)),
    ):
        x = data[key]
        require(x.shape == shape and np.isfinite(x).all(), f"invalid {key}")
    for key in ("position", "weight", "parent"):
        require(np.array_equal(data[key], base[key]), f"changed common probe {key}")


def fraction(a, b, weight=1.0):
    error = (a - b) * weight
    denom = float(np.linalg.norm(b * weight))
    num = float(np.linalg.norm(error))
    require(math.isfinite(denom) and denom > 0 and math.isfinite(num), "invalid norm")
    by_phase = np.linalg.norm(error.reshape(7, -1), axis=1)
    require(
        math.isclose(np.linalg.norm(by_phase), num, rel_tol=1e-12),
        "stage split mismatch",
    )
    return dict(
        numerator=num,
        denominator=denom,
        relative=num / denom,
        within=num / denom <= LIMIT,
        stage_numerators=by_phase.tolist(),
    )


def compare(a, b):
    validate_fields(a, b)
    validate_fields(b, b)
    require(
        (b["weight"] > 0).all() and abs(math.fsum(b["weight"]) - 1) < 1e-13,
        "invalid probe weights",
    )
    w = np.sqrt(b["weight"])[None, :, None]
    slip = fraction(a["slip"], b["slip"], w)
    integral = fraction(a["signed_area_integral"], b["signed_area_integral"])
    return dict(
        slip=slip,
        own_active_signed_integral=integral,
        both_within=slip["within"] and integral["within"],
    )


def references():
    base = arrays(P3 / "principal.npz", BASE_SHA)
    source = arrays(P3 / "increments.npz", CLOCK_SHA)
    clock = source["phase_t_fullforce_linear_yield_iterations"][:, :2]
    refs = {s: arrays(P8 / s / "principal.npz", h) for s, h in SHIFT_SHA.items()}
    for data in refs.values():
        validate_fields(data, base)
    return base, clock, refs


def check_steps(steps, clock, meta):
    require(
        steps.shape == (4156, 6) and np.isfinite(steps).all(), "invalid step history"
    )
    require(np.array_equal(steps[:, :2], clock), "changed native progress")
    force, linear, y, it = steps[:, 2:].T
    require(
        force.min() >= 0
        and force.max() < 1e-10
        and linear.min() >= 0
        and linear.max() <= 1e-10
        and y.max() <= 1e-8,
        "force, linear, or yield gate",
    )
    require(
        (it == np.floor(it)).all() and it.min() >= 0 and it.max() < 60,
        "invalid Newton iterations",
    )
    for name, values in zip(
        ("max_force", "max_linear", "max_bulk_yield"), (force, linear, y), strict=True
    ):
        require(meta[name] == values.max(), f"wrong {name}")


def read_level(folder, q, clock, base, *, rule="duffy"):
    d = folder / f"q{q}"
    meta = json.loads((d / "cost.json").read_text())
    require(meta.get("contact_rule", "duffy") == rule, "different contact rule")
    expected = dict(
        degree=4,
        base_steps=512,
        switch_reverse_split=2,
        active_face_order=q,
        active_points=rules.points(q, rule),
        load_face_order=10,
        volume_order=5,
        elements=12,
        dofs=750,
        attempts_per_stage=STEPS,
        accepted=4156,
        anchors=448,
    )
    require(all(meta[k] == v for k, v in expected.items()), "wrong study setup")
    increments = arrays(d / "increments.npz", meta["increments_sha256"])
    check_steps(increments["phase_t_fullforce_linear_yield_iterations"], clock, meta)
    fields = arrays(d / "principal.npz", meta["principal_sha256"])
    validate_fields(fields, base)
    return meta, fields


def raw_inputs(folder, q, meta, solver):
    raw = folder / f"raw-{q}"
    for filename, expected in [
        (raw / "steps.jsonl", meta["steps_sha256"]),
        (raw / "operators.json", meta["operators_sha256"]),
        (solver, meta["solver_sha256"]),
    ]:
        require(sha(filename) == expected, f"raw source changed: {filename}")
    system = json.loads((raw / "operators.json").read_text())
    weights = system.pop("area")
    require(
        len(weights) == rules.points(q, meta.get("contact_rule", "duffy"))
        and all(x > 0 for x in weights)
        and abs(math.fsum(weights) - 1) < 1e-13,
        "invalid area weights",
    )
    for key in ("normal", "trace"):
        require(len(system.pop(key)) == len(weights), f"wrong {key} count")
    return system


def check_material(record, meta):
    require(
        record["order"] == meta["active_face_order"]
        and record["points"] == meta["active_points"]
        and record["steps_sha256"] == meta["steps_sha256"]
        and record["increments"] == 4156
        and record["observations"] == 448
        and record["active_point_partitions"] >= 4156 * record["points"],
        "material replay does not match",
    )
    for k, limit in [
        ("max_traction_difference_kpa", 1e-8),
        ("maximum_relative_condensed_force", 1e-10),
        ("max_slip_difference_m", 1e-13),
        ("max_signed_area_integral_difference_m3", 1e-13),
    ]:
        require(0 <= record[k] < limit, f"material gate: {k}")


def assess(folder, solver=None):
    base, clock, refs = references()
    levels = []
    previous = None
    for q in ORDERS:
        meta, current = read_level(folder, q, clock, base)
        check_material(
            json.loads((folder / f"q{q}" / "material.json").read_text()), meta
        )
        if solver is not None:
            fixed = raw_inputs(folder, q, meta, solver)
            if not levels:
                baseline = fixed
            require(fixed == baseline, "non-contact operators or grid changed")
        if not levels:
            digest = meta["solver_sha256"]
            for key in ("slip", "signed_area_integral"):
                require(
                    abs(current[key] - base[key]).max() <= 1e-14,
                    "native Q10 replay mismatch",
                )
        require(meta["solver_sha256"] == digest, "mixed solver binaries")
        by_reference = {name: compare(current, ref) for name, ref in refs.items()}
        levels.append(
            dict(
                order=q,
                points=meta["active_points"],
                principal_sha256=meta["principal_sha256"],
                increments_sha256=meta["increments_sha256"],
                comparisons=by_reference,
                both_shifts_within=all(r["both_within"] for r in by_reference.values()),
                previous_vs_current=compare(previous, current)
                if previous is not None
                else None,
            )
        )
        previous = current
    require(
        not any(r["slip"]["within"] for r in levels[0]["comparisons"].values()),
        "P8 baseline failures not reproduced",
    )
    return dict(
        schema="wet-joint-p4-active-rule/1",
        threshold=LIMIT,
        observations=448,
        accepted_steps=4156,
        reference_sha256=SHIFT_SHA,
        solver_sha256=digest,
        raw_files_checked=solver is not None,
        levels=levels,
        plus_vs_minus=compare(refs["plus"], refs["minus"]),
        full_history_relative_upper=None,
        continuum_certified=False,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("solver", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    report = assess(args.folder, args.solver)
    with args.output.open("x", encoding="utf8", newline="\n") as f:
        print(json.dumps(report, indent=2, allow_nan=False), file=f)
    for row in report["levels"]:
        print("Q", row["order"], "both shifts within 0.1%", row["both_shifts_within"])
    raise SystemExit(0 if report["levels"][-1]["both_shifts_within"] else 1)
