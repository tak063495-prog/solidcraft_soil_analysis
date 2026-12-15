"""Bound only the error from carrying the corrected slip into the next increment."""

import argparse
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from contact_travel import coefficients
from face_equilibrium import LIMIT
from slip_balance import (
    ATTO,
    HASHES,
    HERE,
    REFINED,
    STEP,
    check_layout,
    digest,
    geometry,
    integers,
    load,
    move,
    records,
    sources,
    write,
)
from slip_contraction import BOX, WEIGHT_DEPTH, cover, width

PIN = "501910806a385833c3d2d6b5b1d6b7d09076fa04104e667b40f5e8e0f0eeee4b"
OUT = HERE / "contact-travel" / "slip-transfer.json"


def ceil_root(q):
    if q < 0:
        raise ValueError("negative norm")
    n = math.isqrt(q.numerator // q.denominator)
    return n + int(n * n < q)


def bounds(weights, d, radius, load2):
    if (
        weights.shape != (25,)
        or weights.dtype != object
        or min(weights) < 0
        or d <= 0
        or not 0 <= radius <= BOX * ATTO
        or load2 < 1
    ):
        raise ValueError("invalid transfer bound")
    # Radius is already in units of 1e-18 m. W_i encloses the integral of
    # |N_i| sum |N_j| over all cells on which either history could slip.
    field2 = Fraction((6 * radius) ** 2 * sum(weights), d)
    force2 = Fraction(2 * (6 * radius * 200000) ** 2 * (weights @ weights), d * d)
    ratio = ceil_root(force2 / load2)
    return {
        "slip_l2_1e-18_m2": ceil_root(field2),
        "paired_force_1e-18_kn": ceil_root(force2),
        "ratio_1e-18": ratio,
        "remaining_strict_1e-18": int(ATTO * LIMIT) - ratio,
    }


def measure(parent):
    if digest(REFINED) != PIN:
        raise ValueError("different rebalanced endpoint")
    data = load(REFINED)
    g = geometry()
    f, q = integers(g.load)
    scale = Fraction(f @ f, q * q)
    result = {"source": PIN, "step": STEP + 1, "sides": {}}
    for s in HASHES:
        clock, _, u, ids, other, ix, *_ = sources(g, s)
        layout = ids, other, ix
        check_layout(g, *layout)
        meta = load(HERE / "duffy-6" / "comparison.json")["sides"][s]
        record, path, _ = records(parent, s, 6, meta, ix, u, np.isnan(g.constraint))
        item = data["sides"][s]
        radius = item["corrected_error_upper"]
        v = path[STEP - 1]
        _, movement = move(v, np.isnan(g.constraint), item["correction"])
        if (
            item["after"]["status"] != "below"
            or math.ceil(movement * ATTO) != item["change_upper"]
            or movement + Fraction(radius, ATTO) > BOX
            or clock[STEP, 0] != 1
            or clock[STEP, 2] != 5e-5
        ):
            raise ValueError("inconsistent material history")
        p, d, _ = coefficients(v, *layout)
        weights, den, cells, witness = cover(p, d, ix, BOX, WEIGHT_DEPTH)
        if not witness or cells != item["cover"]["possible_cells"]:
            raise ValueError("changed slip support")
        # Both the old and the new displacement may vary by 1 nm from d6.
        b, e = width(v, path[STEP], layout, BOX)
        if cover(b, e, ix, BOX, 0)[2] == 0:
            raise ValueError("unexpected all-stick envelope")
        stats = bounds(weights, den, radius, scale)
        result["sides"][s] = {
            "record": record,
            "old_cells": cells,
            "old_error_1e-18_m": radius,
            "weights": weights.tolist(),
            "denominator": den,
            **stats,
        }
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    data = measure(a.parent)
    for side, r in data["sides"].items():
        print(
            side,
            r["slip_l2_1e-18_m2"],
            r["paired_force_1e-18_kn"],
            r["ratio_1e-18"],
            r["remaining_strict_1e-18"],
        )
    write(data, OUT, a.check)
