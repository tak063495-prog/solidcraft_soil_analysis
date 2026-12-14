"""Compare P8 and each equilibrated shear rule on the same 72 passive probes."""

import argparse
import math
from pathlib import Path

import numpy as np
from pressure_report import HERE, NAMES, digest, expected_rule, history, load, write

REPORTS = {
    4: "d80cf51279a75158b93e700160f59b7dffdd37b1601bbed51a11c474f95e517d",
    5: "c274deb5cc446708153faa446a1a5c8defd44afca0f6d9cacf1fcba3a9ac40b6",
    6: "ccd3ea835e8ce0de5e588df9f366331966aea034c41e968e1eadc3412129a8ae",
}


def indices(clock):
    mask = clock[:, 1] * 64 == np.floor(clock[:, 1] * 64)
    rows = np.flatnonzero(mask)
    expected = np.column_stack(
        [np.repeat(np.arange(7), 64), np.tile(np.arange(1, 65) / 64, 7)]
    )
    if not np.array_equal(clock[rows], expected):
        raise ValueError("wrong observation times")
    return rows + 1


def ranges(error, target, limit):
    """Treat an exactly zero reference separately, including zero against zero."""
    error = np.asarray(error)
    target = np.asarray(target)
    if (
        error.shape != target.shape
        or error.ndim != 1
        or not len(error)
        or not np.isfinite([error, target]).all()
        or np.any(error < 0)
        or np.any(target < 0)
    ):
        raise ValueError("wrong norms")
    nonzero = target > 0
    ratios = np.divide(
        error, target, out=np.zeros_like(error, dtype=float), where=nonzero
    )
    worst = int(np.argmax(np.where(nonzero, ratios, -1))) if nonzero.any() else None
    return {
        "both_zero": int(np.count_nonzero(~nonzero & (error == 0))),
        "nonzero_over_zero": int(np.count_nonzero(~nonzero & (error > 0))),
        "within": int(np.count_nonzero(nonzero & (ratios <= limit))),
        "over": int(np.count_nonzero(ratios > limit)),
        "peak_index": worst,
        "peak_relative": None if worst is None else float(ratios[worst]),
    }


def details(error, b, score, limit, steps):
    """Use the same spatial weights before the time norm as in the archived metric."""
    delta = error.reshape(448, -1)
    ref = b.reshape(448, -1)
    stage, sample = [], {}
    for n in (64, 1):
        diff, base = (
            np.linalg.norm(x.reshape(448 // n, -1), axis=1) for x in (delta, ref)
        )
        if not math.isclose(
            np.linalg.norm(diff), score["numerator"], rel_tol=1e-12
        ) or not math.isclose(
            np.linalg.norm(base), score["denominator"], rel_tol=1e-12
        ):
            raise ValueError("different aggregate")
        if n == 64:
            np.testing.assert_allclose(
                diff, score["stage_numerators"], rtol=1e-12, atol=1e-21
            )
            stage = [
                float(d / r) if r else None for d, r in zip(diff, base, strict=True)
            ]
        else:
            sample = ranges(diff, base, limit)
            sample["exceptions"] = [
                {
                    "stage": NAMES[i // 64],
                    "sample": i % 64 + 1,
                    "increment": int(steps[i]),
                    "numerator": float(d),
                    "denominator": float(r),
                    "relative": float(d / r) if r else None,
                }
                for i, (d, r) in enumerate(zip(diff, base, strict=True))
                if (d / r > limit if r else d > 0)
            ]
            peak = sample.pop("peak_index")
            if peak is not None:
                sample.update(
                    stage=NAMES[peak // 64],
                    sample=peak % 64 + 1,
                    increment=int(steps[peak]),
                )
    return {"stage_relative": dict(zip(NAMES, stage, strict=True)), "samples": sample}


def compare_paths(a, b, steps):
    from compare_wet_joint_quadrature import LIMIT, compare

    for key in ("weight", "position", "parent"):
        if not np.array_equal(a[key], b[key]):
            raise ValueError("different probes")
    scores = compare(a, b)
    weights = np.sqrt(b["weight"])[None, :, None]
    # Match the archived rounding order by weighting the difference.
    slip = scores["slip"]
    delta = (a["slip"] - b["slip"]) * weights
    reference = b["slip"] * weights
    integral = "signed_area_integral"
    probes = ranges(
        np.linalg.norm(delta, axis=(0, 2)),
        np.linalg.norm(reference, axis=(0, 2)),
        LIMIT,
    )
    peak = probes["peak_index"]
    if peak is not None:
        probes["position"] = b["position"][peak].tolist()
    return {
        "aggregate": scores,
        "changed_status": int(np.count_nonzero(a["status"] != b["status"])),
        "trajectories": probes,
        "slip": details(delta, reference, slip, LIMIT, steps),
        "integral": details(
            a[integral] - b[integral],
            b[integral],
            scores["own_active_signed_integral"],
            LIMIT,
            steps,
        ),
    }


def study():
    from compare_wet_joint_quadrature import LIMIT, SHIFT_SHA, references

    _, clock, base = references()
    steps = indices(clock)
    result = {}
    for depth, digest_expected in REPORTS.items():
        root = HERE / f"duffy-{depth}"
        path = root / "comparison.json"
        if digest(path) != digest_expected:
            raise ValueError("changed shear study")
        saved = load(path)
        cases = {}
        for side, reference in base.items():
            rule = expected_rule(side, depth)
            replay, data = history(root / side, side, 9, clock, rule=rule)
            expected = saved["sides"][side]
            if saved["shear_points"] != rule["points"] or any(
                expected[k] != v for k, v in replay.items()
            ):
                raise ValueError("different audit")
            cases[side] = compare_paths(reference, data, steps)
        result[str(depth)] = {
            "report": digest_expected,
            "points": rule["points"],
            "cases": cases,
        }
    return {"limit": LIMIT, "reference": "duffy", "p8": SHIFT_SHA, "depths": result}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = study()
    write(data, args.output, args.check)
    for side, record in data["depths"]["6"]["cases"].items():
        print(
            side,
            record["trajectories"],
            record["slip"]["samples"],
            record["integral"]["samples"],
        )
