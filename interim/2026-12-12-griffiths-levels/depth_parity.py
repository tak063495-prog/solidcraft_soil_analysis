"""Attribute three-plane spread to reflection-odd and reflection-even terms."""

import argparse
import json

import numpy as np
from audit_level import DEPTH_X, HERE, RECHECK_R500, REFERENCE, SECANT, comparison, sha
from audit_managed import require
from retain import verify

OUT = HERE / "depth-parity.json"
FINE = HERE.parent / "2026-12-13-slope-linear" / "full-gravity"
LIMIT = 0.01


def split(values, scale):
    require(
        values.ndim == 3
        and values.shape[0] == 3
        and values.shape[2] == 2
        and values.shape[1] > 0
        and np.isfinite(values).all()
        and np.isfinite(scale)
        and scale > 0,
        "invalid depth field",
    )
    # Difference before normalization to avoid cancellation of a common translation.
    shifted = (values - values[1]) / scale
    front, mid, back = shifted
    p = (front - back) / 2
    q = mid - (front + back) / 2
    odd = 2 * np.sum(p * p, axis=1)
    even = 2 / 3 * np.sum(q * q, axis=1)
    centered = shifted - shifted.mean(axis=0)
    np.testing.assert_allclose(
        odd + even, (centered**2).sum(axis=(0, 2)), rtol=1e-10, atol=1e-25
    )

    def length(x):
        return np.linalg.norm(x, axis=1)

    def gaps(weight):
        d = p * weight
        return np.maximum.reduce([2 * length(d), length(q + d), length(q - d)])

    raw = np.maximum.reduce(
        [length(front - back), length(mid - front), length(mid - back)]
    )
    np.testing.assert_allclose(gaps(1), raw, rtol=1e-11, atol=1e-15)
    peak = int(raw.argmax())
    q_norm = length(q)
    q_at = int(q_norm.argmax())
    # For each point the larger squared midpoint distance is
    # |q|^2 + t^2 |p|^2 + 2t |q dot p|. Thus max gap is monotone for t >= 0.
    retained = None
    if q_norm.max() <= LIMIT:
        if raw.max() <= LIMIT:
            retained = 1.0
        else:
            lo, hi = 0.0, 1.0
            for _ in range(55):
                trial = (lo + hi) / 2
                if gaps(trial).max() <= LIMIT:
                    lo = trial
                else:
                    hi = trial
            retained = lo

    return {
        "measured_peak_node": peak + 1,
        "measured_peak_ratio": float(raw[peak]),
        "measured_exceeding_nodes": (np.flatnonzero(raw > LIMIT) + 1).tolist(),
        "front_back_ratio": float(2 * length(p).max()),
        "midpoint_ratio_at_peak": float(q_norm[peak]),
        "max_midpoint_node": q_at + 1,
        "max_midpoint_ratio": float(q_norm[q_at]),
        "odd_share_of_centered_squares": float(odd.sum() / (odd + even).sum())
        if (odd + even).sum()
        else None,
        "hypothetical_max_odd_fraction_fixed_even": retained,
    }


def summarize(folder, tag, scale):
    samples = verify(folder)
    level = comparison.read(folder / "level.json")
    require(
        level["folder"] == tag and level["reference_file_sha256"] == sha(REFERENCE),
        "wrong comparison source",
    )
    values = np.asarray([samples[k] for k in comparison.DEPTHS])
    require(values.shape == (3, 661, 2), "wrong sample count")
    stats = split(values, scale)
    require(
        np.isclose(
            stats["measured_peak_ratio"],
            level["depth_displacement_variation_over_max"],
            rtol=1e-12,
            atol=1e-15,
        )
        and level["depth_variation_passed"] == (not stats["measured_exceeding_nodes"]),
        "different measured spread",
    )
    return {
        "folder": tag,
        "level_sha256": sha(folder / "level.json"),
        "measured_depth_passed": level["depth_variation_passed"],
        **stats,
    }


def report():
    ref = comparison.load_reference(REFERENCE)
    scale = np.linalg.norm(ref["displacement_xz_m"], axis=1).max()
    return {
        "reference_max_m": float(scale),
        "depth_limit": LIMIT,
        "levels": [
            summarize(folder, tag, scale)
            for folder, tag in (
                (HERE / SECANT, SECANT),
                (HERE / DEPTH_X, DEPTH_X),
                (FINE, RECHECK_R500),
            )
        ],
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    data = report()
    if cli.parse_args().check:
        require(comparison.read(OUT) == data, "different decomposition")
    else:
        with OUT.open("x", encoding="utf8", newline="\n") as stream:
            print(json.dumps(data, indent=2, allow_nan=False), file=stream)
    print(data["levels"][-1])
