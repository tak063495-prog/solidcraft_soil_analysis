"""Bound bulk stresses at each saved endpoint and in the face-equilibrium boxes."""

import argparse
from fractions import Fraction
from pathlib import Path

import numpy as np
from face_balance import (
    DEPTHS,
    HASHES,
    HERE,
    WINDOWS,
    check_layout,
    digest,
    geometry,
    load,
    records,
    sources,
    write,
)
from face_balance import OUT as BALANCE
from face_equilibrium import UNIT

PIN = "3c999fed02eb259e883f732a2411ebb3e9c923f8798b35df3e2af11024ced543"
OUT = HERE / "contact-travel" / "face-elastic.json"
U = 2**27
B = 2**19
E = 2**26
NEAR = 40
BOX = Fraction(1, 10**8)
STRAIN = Fraction(1, 10000)
STRESS = 26


def strain_error():
    # Quantization of B acts on the truncated P8 displacement. The exact B
    # acts on both displacement quantization and the certified correction.
    result = (
        Fraction(105, 32 * B) + 200 * (Fraction(NEAR + 1, U) + BOX) + Fraction(1, E)
    )
    if result >= STRAIN or 251000 * STRAIN + Fraction(6, 100) >= STRESS:
        raise ValueError("insufficient stress allowance")
    return result


def grid(v):
    if v.dtype != np.float64 or not np.isfinite(v).all() or abs(v).max() > 1 / 32:
        raise ValueError("displacement outside integer grid")
    return np.trunc(v * U)


def distance(a, b):
    if a.shape != b.shape or not np.isfinite([a, b]).all():
        raise ValueError("different displacement grids")
    change = abs(a - b).max()
    if change > NEAR:
        raise ValueError("trajectory outside bulk enclosure")
    return int(change)


def stress_limit(largest):
    bounds = [(x + E - 1) // E + STRESS for x in largest]
    x, y, z, xy, yz, zx = bounds
    # The infinity norm bounds every eigenvalue in absolute value.
    # Compare twice the row-sum bound with 2c cos(30 deg) = 1000 sqrt(3).
    bound = max(x + xy + zx, y + xy + yz, z + yz + zx)
    if (2 * bound) ** 2 >= 3 * 1000**2:
        raise ValueError("cannot prove elasticity")
    return {
        "max_grid_components": largest,
        "component_upper_kpa": bounds,
        "principal_abs_upper_kpa": bound,
    }


def peak(sample, operators):
    strain_error()
    if len(operators) != 12 or sample.shape != (4156, 750):
        raise ValueError("wrong bulk layout")
    largest = np.zeros(6)
    for b, ids, d, s, law in operators:
        if (
            b.shape != (125, 6, 105)
            or d.shape != (6, 6)
            or not np.isfinite(b).all()
            or not np.isfinite(d).all()
            or not np.array_equal(s, [100, 100, 100, 0, 0, 0])
            or law["flow"] != "non_associated"
            or law["cohesion_kpa"] != 1000
            or law["friction_deg"] != 30
            or law.get("tension_cutoff_kpa") is not None
        ):
            raise ValueError("different stress law")
        p = np.trunc(b * B).reshape(-1, 105)
        q = np.trunc(d)
        if (
            abs(p).sum(axis=1).max() + 105 > 200 * B
            or abs(q).sum(axis=1).max() + 6 > 251000
        ):
            raise ValueError("coefficient norm outside proof")
        # Integer dot products in binary64. The absolute sums are bounded
        # by (U/32)*200*B and (E/100)*251000 respectively, both < 2^53.
        for start in range(0, len(sample), 256):
            strain = np.trunc(
                (sample[start : start + 256, ids] @ p.T) * (E / (B * U))
            ).reshape(-1, 6)
            if abs(strain).max() * 100 > E:
                raise ValueError("strain too large")
            stress = E * s - strain @ q.T
            largest = np.maximum(largest, abs(stress).max(axis=0))
    return stress_limit(list(map(int, largest)))


def measure(paths, stop):
    if digest(BALANCE) != PIN:
        raise ValueError("different force certificates")
    faces = load(BALANCE)
    g = geometry()
    sides = {}
    for side in HASHES:
        clock, _, u, ids, other, ix, *_ = sources(g, side)
        check_layout(g, ids, other, ix)
        ref = grid(u.reshape(4156, 750))
        if stop.exists():
            raise InterruptedError("stopped before stress check")
        result = peak(ref, g.operators)
        result["max_grid_difference"] = {}
        for depth, parent in zip(DEPTHS, (None, *paths), strict=True):
            if stop.exists():
                raise InterruptedError("stopped before trajectory check")
            meta = (
                None
                if parent is None
                else load(HERE / f"duffy-{depth}" / "comparison.json")["sides"][side]
            )
            record, v, _ = records(
                parent, side, depth, meta, ix, u, np.isnan(g.constraint)
            )
            case = faces["cases"][str(depth)][side]
            if record != case["record"] or len(clock) != len(v):
                raise ValueError("different fixed trajectory")
            result["max_grid_difference"][str(depth)] = distance(ref, grid(v))
            for name, (a, b) in WINDOWS.items():
                window = case["windows"][name]
                if (
                    window["first"] != a
                    or window["last"] != b
                    or window["largest_linear_radius_1e-18_m"] > BOX * UNIT
                    or (depth != "p8" and window["enclosed"] != b - a + 1)
                ):
                    raise ValueError("unproved branch or excessive correction")
        sides[side] = result
    return {
        "balance": PIN,
        "displacement_grid": U,
        "strain_grid": E,
        "allowance_m": str(BOX),
        "max_grid_change": NEAR,
        "stress_allowance_kpa": STRESS,
        "endpoints": 4156,
        "points_per_endpoint": 1500,
        "sides": sides,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("paths", type=Path, nargs=3)
    p.add_argument("--stop", type=Path, required=True)
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    data = measure(a.paths, a.stop)
    print(data["sides"])
    write(data, OUT, a.check)
