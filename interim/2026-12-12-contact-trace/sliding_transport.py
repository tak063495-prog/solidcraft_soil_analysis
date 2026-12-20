"""Per-step tangent error transport on a certified progressive sliding path.

Index zero of each factor array corresponds to the update 829 -> 830.
All magnitudes are rounded outwards with Python integers. Never multiply
successive whole-history attenuation rates.
"""

import argparse
import json
import math
from fractions import Fraction
from itertools import pairwise
from pathlib import Path

import direction_bound as d
import numpy as np
from chain_balance import start
from chain_bounds import history_ratio, up
from direction_balance import ANGULAR, certificate, prior_files
from face_equilibrium import LIMIT
from normal_rational import basis, split

B = d.BITS
STEP = 854


def sector(t, err):
    """Enclose all trial directions by positive slopes lo/B through hi/B."""
    x, y, _ = t.transpose(1, 0, 2)
    dx, dy = np.diff(x[1:], axis=0), np.diff(y[1:], axis=0)
    xmin = np.vstack((x[1] - err, dx - 2 * err))
    xmax = np.vstack((x[1] + err, dx + 2 * err))
    ymin = np.vstack((y[1] - err, dy - 2 * err))
    ymax = np.vstack((y[1] + err, dy + 2 * err))
    if min(xmin.flat) <= 0 or min(ymin.flat) <= 0:
        raise ValueError("positive directions required")
    lo = min((B * ymin // xmax).flat)
    hi = max(up(B * ymax, xmin).flat)
    a = max((B * ymax[1:] - lo * xmin[1:]).flat)
    b = max((hi * xmax[1:] - B * ymin[1:]).flat)
    transverse = max(
        0, up(a, math.isqrt(B**2 + lo**2)), up(b, math.isqrt(B**2 + hi**2))
    )
    return lo, hi, transverse


def turn_bounds(t, err, lo, hi, low, *, hull=False):
    """Outward bounds on the turn from each sliding radius to the next trial."""
    x, y, _ = t.transpose(1, 0, 2)
    left = np.min(B * (y[1:] - err) // (x[1:] + err), axis=1)
    right = np.max(up(B * (y[1:] + err), x[1:] - err), axis=1)
    dx = np.diff(x[1:], axis=0)
    dy = np.diff(y[1:], axis=0)
    a, b = dx - 2 * err, dx + 2 * err
    c, d0 = dy - 2 * err, dy + 2 * err
    # If the last trial stuck, the new trial is the raw displacement.
    # Otherwise it is the previous radius vector plus the increment.
    # For fixed slopes its slope is a weighted mean with nonnegative
    # weights. The extremes occur at the lower bound on the old horizontal
    # component or in the limit of an infinite old component.
    result = []
    l, h = left[0], right[0]
    lower, upper = l, h
    for i in range(len(dx)):
        if not lo <= l <= h <= hi:
            raise ValueError("lost common sector")
        p = up(max(B * d0[i] - l * a[i]), math.isqrt(B * B + l * l))
        q = up(max(h * b[i] - B * c[i]), math.isqrt(B * B + h * h))
        result.append(max(0, p, q))
        twice = low[i] * B // (math.isqrt(B * B + h * h) + 1)
        u = min((twice * l + 2 * B * c[i]) // (twice + 2 * b[i]))
        v = max(up(twice * h + 2 * B * d0[i], twice + 2 * a[i]))
        l = max(lo, min(left[i + 1], l, u))
        h = min(hi, max(right[i + 1], h, v))
        lower, upper = min(lower, l), max(upper, h)
    return (lower, upper) if hull else result


def rates(t, err, *, components=False, local=False, angular=False):
    x, y, p = t.transpose(1, 0, 2)
    dx, dy, dp = [np.diff(u, axis=0) for u in (x, y, p)]
    low = 3 * (p[1:] - err).min(axis=1)
    high = 3 * (p[1:] + err).max(axis=1)
    if min(low) <= 0 or max((dp[1:] + 2 * err).flat) >= 0:
        raise ValueError("need strictly positive and decreasing radii")
    lo, hi, transverse = sector(t, err)
    # After an existing slip the next trial norm is at least R_old + e.dt.
    # Lower bound twice the excess over R_new using the common sector.
    along = (B * (dx[1:] - 2 * err) + lo * (dy[1:] - 2 * err)) // (
        math.isqrt(B**2 + hi**2) + 1
    )
    excess = (2 * along + 3 * (-dp[1:] - 2 * err)).min(axis=1)
    if min(excess) <= 0:
        raise ValueError("nonpositive excess")
    rho = up(high[1:] * B, high[1:] + excess)
    # The loss of a tangential perturbation at step j is bounded by
    # (T_j + |delta R_j|) / (R_j + T_j + |delta R_j|).
    squared = ((abs(dx) + 2 * err) ** 2 + (abs(dy) + 2 * err) ** 2).max(axis=1)
    span = np.array([2 * (math.isqrt(z) + 1) for z in squared], object) + 3 * (
        abs(dp) + 2 * err
    ).max(axis=1)
    loss = up(B * span, low + span)
    inside = (
        4 * ((abs(x[1:-1]) + err) ** 2 + (abs(y[1:-1]) + err) ** 2)
        <= 9 * (p[1:-1] - err) ** 2
    ).all(axis=1)
    turns = None
    if local:
        turns = turn_bounds(t, err, lo, hi, low)
        # Bound each ratio on the same Bernstein control, then take
        # the maximum. Positive denominators make this a valid upper
        # bound also for all convex combinations of the controls.
        sq = (abs(dx) + 2 * err) ** 2 + (abs(dy) + 2 * err) ** 2
        pairs = 2 * np.frompyfunc(lambda r: math.isqrt(r) + 1, 1, 1)(sq) + 3 * (
            abs(dp) + 2 * err
        )
        loss = np.minimum(loss, up(B * pairs, 3 * (p[1:] - err) + pairs).max(axis=1))
        high_pt = 3 * (p[2:] + err)
        excess_pt = 2 * along + 3 * (-dp[1:] - 2 * err)
        rho = np.minimum(rho, up(B * high_pt, high_pt + excess_pt).max(axis=1))
    inactive = np.logical_and.accumulate(inside)
    values = np.zeros(len(rho), object)
    radial = np.zeros_like(values)
    tangent = np.zeros_like(values)
    sine_bound = np.zeros_like(values)
    product = B
    for j in reversed(range(len(rho))):
        product = up(product * rho[j], B)
        if inactive[j]:
            continue
        sine = up(2 * transverse * B, low[j])
        if turns is not None:
            sine = min(sine, up(2 * turns[j] * B, low[j] + 2 * min(along[j])))
        sine_bound[j] = sine
        factor = math.isqrt(sine**2 + loss[j] ** 2) + 1
        values[j] = up(product * factor, B)
        radial[j] = up(product * sine, B)
        tangent[j] = up(product * loss[j], B)
    if angular:
        return rho, sine_bound, loss
    if components:
        return values, radial, tangent, loss
    return values


def one_projection(t, err):
    """Cross-check without any later contraction, with the full sector."""
    radius = 3 * min((t[1:, 2] - err).flat)
    values = []
    for a, b in pairwise(t[:-1]):
        x, y, p = abs(b - a) + 2 * err
        twice = 2 * (math.isqrt(max(x * x + y * y)) + 1) + 3 * max(p)
        values.append(d.projected_rate(t, err, twice, radius))
    return np.asarray(values, object)


def certify(blocks, depth=4, *, local=False):
    if not 3 <= len(blocks) <= d.HISTORY_BLOCKS or not 0 <= depth <= 7:
        raise ValueError("unsupported span")
    root, m = basis()[0]
    t = np.stack(blocks, axis=1) * (m * d.BOX.denominator)
    factors = np.zeros(len(blocks) - 2, object)
    simple = np.zeros_like(factors)
    visits = leaves = 0

    def walk(q, h, j):
        nonlocal visits, leaves
        visits += 1
        err = m * d.BOX.denominator * 16**j + 2 * d.UNIT * d.BOX.numerator * abs(h).sum(
            axis=1
        )
        old = d.local(q, err, project=True)
        if old == 0:
            return
        if j < depth:
            for op in split():
                walk(q @ op.T, op @ h, j + 1)
            return
        if old is None or old >= B:
            raise ValueError("progressive slip not certified")
        leaves += 1
        # Both per-contribution estimates enclose the same derivative.
        np.maximum(factors, np.minimum(old, rates(q, err, local=local)), out=factors)
        np.maximum(simple, one_projection(q, err), out=simple)

    for face in t:
        walk(face, root, 0)
    if not 0 < max(factors) < B:
        raise ValueError("invalid rates")
    return {
        "visits": visits,
        "possible_cells": leaves,
        "depth": depth,
        "factors_ppb": factors.tolist(),
        "one_projection_ppb": simple.tolist(),
    }


def propagate(cumulative, factors):
    rows = np.asarray(cumulative, object)
    if rows.shape != (len(factors) - 1, 25) or any(
        type(x) is not int or x < 0 for x in rows.flat
    ):
        raise ValueError("invalid cumulative contact bounds")
    if any(type(x) is not int or not 0 <= x < B for x in factors):
        raise ValueError("invalid factor")
    # The archived 831 bound already includes the 830 contribution.
    diffs = np.diff(rows, axis=0, prepend=np.zeros((1, 25), object))
    if min(diffs.flat) < 0:
        raise ValueError("decreasing history")
    return up(np.array([max(factors[:2]), *factors[2:]], object) @ diffs, B)


def transport(parent, step=STEP):
    if not STEP <= step <= d.HISTORY_END:
        raise ValueError("outside projected history range")
    last = d.source()
    cross = d.output(836).with_name("angular-836.json")
    if d.digest(cross) != ANGULAR or d.load(cross)["reference"] != d.digest(
        d.output(836)
    ):
        raise ValueError("angular cross-check mismatch")
    previous, chain = d.predecessors(
        step,
        last["source"],
        angular=d.load(cross)["source"],
        replacements=prior_files(step),
    )
    g = d.geometry()
    f, q = d.integers(g.load)
    scale = Fraction(f @ f, q * q)
    results = {}
    next_history = step > d.PROJECT_END
    # Past the archive recheck the entire pinned prefix through 861,
    # then compute a fresh rate without declaring another force endpoint.
    for side, ref in certificate(min(step, d.PROJECT_END)).items():
        _, _, u, ids, other, ix, *_ = d.sources(g, side)
        layout = ids, other, ix
        key, _, total, raw, _, end = start(g, side, parent, step, previous, layout)
        if key != ref["record"]:
            raise ValueError("wrong path")
        # Include the stored sticking point at 829, exactly as in direction_bound.
        meta = d.load(d.HERE / "duffy-6" / "comparison.json")["sides"][side]
        record, path, _ = d.records(
            parent, side, 6, meta, ix, u, np.isnan(g.constraint)
        )
        blocks = [d.controls(path[d.STEP - 2], layout), *raw, d.controls(end, layout)]
        old = d.certify(blocks, project=True)
        archived = (
            d.certify(blocks[: d.PROJECT_END - d.STEP + 2], project=True)
            if next_history
            else old
        )
        if (
            record != key
            or len(blocks) != step - d.STEP + 2
            or any(ref[k] != v for k, v in archived.items())
        ):
            raise ValueError("direction certificate mismatch")
        audit = certify(blocks, local=step >= 869)
        if any(audit[k] != old[k] for k in ("visits", "depth", "possible_cells")):
            raise ValueError("different subdivision")
        rows = [previous[j]["sides"][side]["outgoing"] for j in range(d.STEP + 1, step)]
        if next_history:
            audit["direction"] = old
        original = d.attenuate(total, old["rate_ppb"])
        tight = propagate(rows, audit["factors_ppb"])
        simple = propagate(rows, audit["one_projection_ppb"])
        if not np.all(tight <= simple) or not np.all(simple <= original):
            raise ValueError("worse component")
        audit.update(
            record=key,
            old_incoming=original.tolist(),
            incoming=tight.tolist(),
            one_projection=simple.tolist(),
            one_projection_upper=history_ratio(simple, scale),
            history_upper=history_ratio(tight, scale),
            old_history_upper=history_ratio(original, scale),
        )
        results[side] = audit
        print(side, audit["old_history_upper"], audit["history_upper"], flush=True)
    return {"step": step, "prior": chain, "sides": results}


def reassess(raw, proof):
    """The equilibrium box and correction are unchanged. Only tighten final history."""
    if (
        raw["step"] != STEP
        or proof["step"] != STEP
        or raw["prior"] != proof["prior"]
        or raw["prior"] != d.digest(d.output(STEP - 1))
        or set(raw["sides"]) != set(d.HASHES)
        or set(proof["sides"]) != set(d.HASHES)
    ):
        raise ValueError("different endpoint or history")
    g = d.geometry()
    f, q = d.integers(g.load)
    scale = Fraction(f @ f, q * q)
    sides = {}
    previous, _ = d.predecessors(
        STEP,
        d.source()["source"],
        angular=raw["source"],
        replacements=prior_files(STEP),
    )
    for side, old in raw["sides"].items():
        audit = proof["sides"][side]
        a = old["after"]
        if (
            old["record"] != audit["record"]
            or old["incoming"] != audit["old_incoming"]
            or a["history_upper"] != audit["old_history_upper"]
            or a["status"] != "unresolved"
            or not 0 < old["factor_ppb"] < B
            or old["change_upper"] + old["corrected_error_upper"] > d.BOX * d.ATTO
        ):
            raise ValueError("unexpected candidate")
        rows = [previous[j]["sides"][side]["outgoing"] for j in range(d.STEP + 1, STEP)]
        for rates_key, vector_key, bound_key in [
            ("factors_ppb", "incoming", "history_upper"),
            ("one_projection_ppb", "one_projection", "one_projection_upper"),
        ]:
            forces = propagate(rows, audit[rates_key])
            if (
                forces.tolist() != audit[vector_key]
                or history_ratio(forces, scale) != audit[bound_key]
            ):
                raise ValueError("different history sum")
        c = a["center_floor"]
        r = a["radius_upper"]
        h = audit["history_upper"]
        upper = c + 1 + r + h
        check = c + 1 + r + audit["one_projection_upper"]
        if not upper <= check < d.ATTO * LIMIT:
            raise ValueError("both history bounds must independently pass")
        after = {
            **a,
            "history_upper": h,
            "lower": max(0, c - r - h),
            "upper": upper,
            "sum_upper": upper,
            "status": "below",
            "one_projection_upper": check,
        }
        # Preserve the paired upper bound. It was evaluated on the original,
        # larger history box, and still bounds the smaller uncertainty set.
        if upper >= a["mixed_upper"]:
            raise ValueError("not a strict improvement")
        sides[side] = {**old, "transport": audit, "after": after}
    return {
        **raw,
        "sides": sides,
        "reference": d.digest(d.output(STEP)),
        "history_check": "stepwise_sector_product",
    }


def verify(parent, *, check, history_only=None):
    if history_only is None:
        raw = d.load(d.output(STEP))
        result = reassess(raw, transport(parent))
        path = d.output(STEP).with_name(f"refined-{STEP}.json")
    else:
        result = transport(parent, history_only)
        path = d.output(history_only).with_name(f"transport-{history_only}.json")
    if check:
        if result != d.load(path):
            raise ValueError("different transport or refinement")
    else:
        with path.open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(result, stream, sort_keys=True, indent=2)
            stream.write("\n")
    for side, rec in result["sides"].items():
        if history_only is None:
            print(side, rec["after"]["one_projection_upper"], rec["after"]["upper"])
        else:
            print(side, rec["old_history_upper"], rec["history_upper"])
    print(path, d.digest(path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("--check", action="store_true")
    parser.add_argument(
        "--history-only",
        type=int,
        metavar="STEP",
        help="evaluate incoming history only, without a residual verdict",
    )
    args = parser.parse_args()
    verify(args.parent, check=args.check, history_only=args.history_only)
