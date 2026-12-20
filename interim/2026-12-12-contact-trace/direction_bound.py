"""Bound the part of a displacement error that survives the next sliding update."""

import argparse
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from chain_balance import (
    ATTO,
    BULK,
    HASHES,
    HERE,
    INPUT,
    PIN,
    REFINED,
    STEP,
    STRESS,
    TRANSFER,
    check_layout,
    digest,
    geometry,
    load,
    output,
    predecessors,
    records,
    sources,
    write,
)
from chain_bounds import history_ratio, up
from face_equilibrium import integers
from normal_rational import basis, split
from slip_chain import UNIT, controls
from slip_contraction import BOX

FIRST = 835
END = 840
PROJECT_END = 861
# The Python sector bound can also inspect the next incoming history.
# This does not extend the archived projection or the force integrator.
HISTORY_END = PROJECT_END + 19
HISTORY_BLOCKS = HISTORY_END - STEP + 2
PROJECT_ARCHIVE = "c0473142b39418d8bc5700360bfc4f492ddb4a90e757e9023740288ca6283949"
BITS = 10**9
ARCHIVE = "a79235734d5145d94a20c92e53d80314bbb9a42a991090d67a84b97c47593f42"
OUT = HERE / "contact-travel" / "direction-bound.json"
PROJECT_OUT = OUT.with_name("projected-bound.json")
PREFIX_OUT = OUT.with_name("projected-prefix.json")


def attenuate(total, rate):
    if (
        total.shape != (25,)
        or total.dtype != object
        or min(total) < 0
        or type(rate) is not int
        or not 0 <= rate < BITS
    ):
        raise ValueError("invalid accumulated error")
    return up(total * rate, BITS)


def projected_rate(t, err, twice_length, twice_radius):
    """Bound the next tangent projector on this step's displacement derivative."""
    x, y, _ = t.transpose(1, 0, 2)
    dx, dy = np.diff(x[1:], axis=0), np.diff(y[1:], axis=0)
    # All Bernstein coefficients are positive after including the boxes.
    # Start with the trial vector at first sliding, then enclose every
    # subsequent increment. Positive sums and radial clipping stay in this cone.
    xmin = np.vstack((x[1] - err, dx - 2 * err))
    xmax = np.vstack((x[1] + err, dx + 2 * err))
    ymin = np.vstack((y[1] - err, dy - 2 * err))
    ymax = np.vstack((y[1] + err, dy + 2 * err))
    if min(xmin.flat) <= 0 or min(ymin.flat) <= 0 or twice_radius <= 0:
        raise ValueError("invalid tangent sector")
    lo = min((BITS * ymin // xmax).flat)
    hi = max(up(BITS * ymax, xmin).flat)
    # Signed perpendicular motion decreases as the previous angle increases.
    # Use only the increments from 831 onwards for the angle of the next trial.
    a = max((BITS * ymax[1:] - lo * xmin[1:]).flat)
    b = max((hi * xmax[1:] - BITS * ymin[1:]).flat)
    transverse = max(
        up(a, math.isqrt(BITS**2 + lo**2)), up(b, math.isqrt(BITS**2 + hi**2)), 0
    )
    sine = up(2 * transverse * BITS, twice_radius)
    loss = up(twice_length * BITS, twice_radius + twice_length)
    # In radial and transverse coordinates the row has size bounded by
    # hypot(sin(theta), 1-rho); the radius derivative has only its first entry.
    return math.isqrt(sine * sine + loss * loss) + 1


def local(t, err, *, project=False):
    """t includes 829 and the final update. Bounds are in a common unit."""
    x, y, p = t.transpose(1, 0, 2)
    if min((p - err).flat) <= 0:
        raise ValueError("nonpositive contact pressure")
    # Outside this set no path can have slipped before the final update.
    if np.all(
        4 * ((abs(x[1:-1]) + err) ** 2 + (abs(y[1:-1]) + err) ** 2)
        <= 9 * (p[1:-1] - err) ** 2
    ):
        return 0
    dx, dy, dp = [np.diff(v, axis=0) for v in (x, y, p)]
    if (
        min(x[1] - err) <= 0
        or min(y[1] - err) <= 0
        or min(dx[1:].flat) <= 2 * max(err)
        or min(dy[1:].flat) <= 2 * max(err)
        or max(dp[1:].flat) >= -2 * max(err)
    ):
        return None
    # T is an upper bound for all tangential step lengths. H bounds
    # twice the maximum radius change; R bounds twice the minimum radius.
    T = math.isqrt(max(((abs(dx) + 2 * err) ** 2 + (abs(dy) + 2 * err) ** 2).flat)) + 1
    H = 3 * max((abs(dp) + 2 * err).flat)
    R = 3 * min((p[1:] - err).flat)
    if project:
        return projected_rate(t, err, 2 * T + H, R)
    return up((4 * T + H) * BITS, R)


def certify(blocks, depth=4, *, project=False):
    if not 3 <= len(blocks) <= HISTORY_BLOCKS or not 0 <= depth <= 7:
        raise ValueError("unsupported span")
    root, m = basis()[0]
    t = np.stack(blocks, axis=1) * (m * BOX.denominator)
    rate = 0
    leaves = 0
    visits = 0

    def visit(q, h, j):
        nonlocal rate, leaves, visits
        visits += 1
        # Integer conversion of the root displacement and the possible
        # movement of all face nodes in their independent 1 nm boxes.
        err = m * BOX.denominator * 16**j + 2 * UNIT * BOX.numerator * abs(h).sum(
            axis=1
        )
        r = local(q, err, project=project)
        if r == 0:
            return
        if j < depth:
            for op in split():
                visit(q @ op.T, op @ h, j + 1)
            return
        if r is None or r >= BITS:
            raise ValueError("progressive sliding not certified")
        rate = max(rate, r)
        leaves += 1

    for face in t:
        visit(face, root, 0)
    if not 0 < rate < BITS:
        raise ValueError("no active region")
    return {
        "depth": depth,
        "visits": visits,
        "possible_cells": leaves,
        "rate_ppb": rate,
    }


def source():
    if (
        digest(REFINED) != PIN
        or digest(TRANSFER) != INPUT
        or digest(BULK) != STRESS
        or digest(output(FIRST - 1)) != ARCHIVE
    ):
        raise ValueError("different sliding archive")
    last = load(output(FIRST - 1))
    predecessors(FIRST, last["source"])
    return last


def bound(parent, *, project=False, prefixes=False):
    project = project or prefixes
    last = source()
    anchor, end = (END, PROJECT_END) if project else (FIRST - 1, END)
    if project:
        if digest(output(END)) != PROJECT_ARCHIVE:
            raise ValueError("different continuation")
        last = load(output(END))
        predecessors(END + 1, load(output(FIRST - 1))["source"], angular=last["source"])
    g = geometry()
    f, q = integers(g.load)
    scale = Fraction(f @ f, q * q)
    result = {
        "archive": digest(output(anchor)),
        "first": STEP,
        "end": end,
        "box": int(BOX * ATTO),
        "sides": {},
    }
    if project:
        result["method"] = "tangent_sector"
        result["anchor"] = anchor
    for side in HASHES:
        clock, _, u, ids, other, ix, *_ = sources(g, side)
        layout = ids, other, ix
        check_layout(g, *layout)
        meta = load(HERE / "duffy-6" / "comparison.json")["sides"][side]
        record, path, _ = records(parent, side, 6, meta, ix, u, np.isnan(g.constraint))
        old = last["sides"][side]
        loading = clock[STEP - 1 : end]
        if (
            record != old["record"]
            or old["after"]["status"] != "below"
            or not np.all(loading[:, 0] == 1)
            or not np.all(loading[:, 2] == 5e-5)
        ):
            raise ValueError("different load or archive")
        blocks = [controls(v, layout) for v in path[STEP - 2 : end]]
        # The stored point at step 829 lies in the cone; its slip is zero.
        x, y, p = blocks[0].transpose(1, 0, 2)
        if not np.all(4 * ((abs(x) + 1) ** 2 + (abs(y) + 1) ** 2) <= 9 * p**2):
            # A whole triangle may require subdivision to prove sticking.
            from contact_travel import coefficients
            from stick_prefix import cone

            if cone(coefficients(path[STEP - 2], *layout)[0])[0] != "inside":
                raise ValueError("unverified stick prefix")
        total = np.array(old["outgoing"], object)
        if prefixes:
            rows = []
            for j in range(anchor + 1, end + 1):
                part = blocks[: j - STEP + 2]
                current = certify(part, project=True)
                previous = certify(part)
                proof = attenuate(total, current["rate_ppb"])
                row = {"step": j, **current, "original_ppb": previous["rate_ppb"]}
                if j == anchor + 1:
                    row.update(
                        directional_upper=history_ratio(proof, scale),
                        incoming=proof.tolist(),
                    )
                rows.append(row)
            result["sides"][side] = {"record": record, "bounds": rows}
            continue
        info = certify(blocks, project=project)
        carry = attenuate(total, info["rate_ppb"])
        result["sides"][side] = {
            "record": record,
            **info,
            "previous_upper": history_ratio(total, scale),
            "directional_upper": history_ratio(carry, scale),
            "incoming": carry.tolist(),
        }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("--check", action="store_true")
    parser.add_argument(
        "--project",
        action="store_true",
        help="bound the disk tangent projection through 861",
    )
    parser.add_argument(
        "--prefixes",
        action="store_true",
        help="verify new and original bounds separately at every prefix",
    )
    args = parser.parse_args()
    data = bound(args.parent, project=args.project, prefixes=args.prefixes)
    out = PREFIX_OUT if args.prefixes else PROJECT_OUT if args.project else OUT
    for key, row in data["sides"].items():
        if args.prefixes:
            print(key, len(row["bounds"]), row["bounds"][0]["directional_upper"])
        else:
            print(
                key, {k: v for k, v in row.items() if k not in ("incoming", "record")}
            )
    write(data, out, args.check)
