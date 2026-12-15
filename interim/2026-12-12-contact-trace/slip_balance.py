"""Rebalance the first sliding endpoint for both signs, preserving the archived d6 paths."""

import argparse
import math
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from face_elastic import BOX as BULK_BOX
from face_elastic import OUT as BULK
from first_slip import (
    ATTO,
    BALANCE,
    HASHES,
    HERE,
    PIN,
    STEP,
    build,
    check_layout,
    corrected,
    digest,
    enclose,
    geometry,
    integers,
    load,
    moments,
    path_pair,
    records,
    sources,
    sticking,
    write,
)
from first_slip import OUT as ONSET
from slip_contraction import BOX, compliance, contract, enclosure, step_bound, width

START = "23600c64c535c8cfad0539b74b83ec2eb0ce2a3e37b52956dda7e6dd2052b131"
STRESS = "8db22283fb9236ba8ae947548cc7e5ecae759936fcf98088c537db988cebfd6e"
OUT = HERE / "contact-travel" / "slip-balance.json"
REFINED = OUT.with_name("slip-balance-15.json")


def move(v, free, ticks):
    if (
        v.shape != (750,)
        or free.shape != (750,)
        or free.dtype != bool
        or free.sum() != 600
        or len(ticks) != 600
        or not all(type(k) is int and abs(k) <= BOX * ATTO for k in ticks)
    ):
        raise ValueError("invalid displacement correction")
    result = v.copy()
    result[free] = [
        float(Fraction(float(a)) + Fraction(b, ATTO))
        for a, b in zip(v[free], ticks, strict=True)
    ]
    pair, d = integers(np.stack([v, result]))
    change = Fraction(max(abs(pair[1] - pair[0])), d)
    if change > BOX:
        raise ValueError("correction outside box")
    return result, change


def evaluate(g, k, layout, verified, x, exe, old, current, depth, rate):
    c = path_pair(old, current, layout)
    base = sticking(g, k, layout, current)
    rows = moments(exe, c, depth)
    info = enclose(g, base, rows, layout)
    info.update(depth=depth, visits=sum(r[0] for r in rows))
    guess, eta = step_bound(verified, x, corrected(g, base, rows, layout))
    bound = enclosure(eta, rate)
    return info, guess, math.ceil(eta * ATTO), math.ceil(bound * ATTO)


def solve(
    g, k, layout, verified, x, exe, old, v, previous_radius, expected, stop, depth
):
    p, den = width(old, v, layout, previous_radius)
    region = contract(p, den, layout[2], x)
    rate = region["factor_ppm"]
    before, guess, eta0, r0 = evaluate(g, k, layout, verified, x, exe, old, v, 12, rate)
    if before != expected or before["status"] != "exceeds":
        raise ValueError("changed initial force residual")
    # Store every component. Only the free DOFs move, in ascending order.
    ticks = [round(-float(y) * ATTO) for y in guess]
    candidate, change = move(v, np.isnan(g.constraint), ticks)
    if stop.exists():
        raise InterruptedError("stopped before corrected integral")
    after, _, eta1, r1 = evaluate(
        g, k, layout, verified, x, exe, old, candidate, depth, rate
    )
    lo = max(0, math.floor(change * ATTO) - r1)
    hi = min(r0, math.ceil(change * ATTO) + r1)
    if lo > hi or math.ceil(change * ATTO) + r1 > BOX * ATTO:
        raise ValueError("inconsistent displacement enclosures")
    return {
        "cover": region,
        "before": before,
        "after": after,
        "initial_defect": eta0,
        "corrected_defect": eta1,
        "initial_error_range": [lo, hi],
        "corrected_error_upper": r1,
        "change_upper": math.ceil(change * ATTO),
        "correction": ticks,
    }


def run(parent, stop, depth=14):
    if depth not in (14, 15):
        raise ValueError("invalid integration depth")
    if digest(BALANCE) != PIN or digest(BULK) != STRESS or digest(ONSET) != START:
        raise ValueError("different source archive")
    archive = load(ONSET)
    if archive["balance"] != PIN or archive["step"] != STEP or BOX > BULK_BOX:
        raise ValueError("wrong onset or bulk range")
    if stop.exists():
        raise InterruptedError("stopped before assembly")
    g = geometry()
    k = integers(g.k)
    info = {
        "step": STEP,
        "source": START,
        "elastic": STRESS,
        "units": ATTO,
        "box": int(BOX * ATTO),
        "sides": {},
    }
    layout = None
    with TemporaryDirectory() as tmp:
        exe, source = build(Path(tmp))
        if source != archive["source"]:
            raise ValueError("changed integrator")
        for side in HASHES:
            if stop.exists():
                raise InterruptedError("stopped before next side")
            clock, _, u, ids, other, ix, *_ = sources(g, side)
            check_layout(g, ids, other, ix)
            if layout is None:
                layout = ids, other, ix
                verified, x = compliance(g, layout)
            for a, b in zip(layout, (ids, other, ix), strict=True):
                np.testing.assert_array_equal(a, b)
            meta = load(HERE / "duffy-6" / "comparison.json")["sides"][side]
            record, path, _ = records(
                parent, side, 6, meta, ix, u, np.isnan(g.constraint)
            )
            ref = archive["cases"][side]["6"]
            base = load(BALANCE)["cases"]["6"][side]
            prefix = base["windows"]["stick"]
            if (
                record != ref["record"]
                or record != base["record"]
                or prefix["enclosed"] != STEP - 1
                or prefix["below"] != STEP - 1
                or clock[STEP - 1, 0] != 1
                or clock[STEP - 1, 2] != 5e-5
            ):
                raise ValueError("unproved stick history")
            prior = Fraction(prefix["largest_linear_radius_1e-18_m"], ATTO)
            result = solve(
                g,
                k,
                layout,
                verified,
                x,
                exe,
                path[STEP - 2],
                path[STEP - 1],
                prior,
                ref["rows"][-1],
                stop,
                depth,
            )
            info["sides"][side] = result
            print(
                side,
                result["cover"],
                result["after"],
                result["initial_error_range"],
                result["corrected_error_upper"],
                flush=True,
            )
    return info


def compare(previous, refined):
    if {k: v for k, v in previous.items() if k != "sides"} != {
        k: v for k, v in refined.items() if k != "sides"
    }:
        raise ValueError("different problem")
    for side in HASHES:
        a, b = previous["sides"][side], refined["sides"][side]
        if any(
            a[k] != b[k]
            for k in ("before", "cover", "initial_defect", "change_upper", "correction")
        ):
            raise ValueError("different corrected endpoint")
        left, right = a["after"], b["after"]
        if not (
            left["depth"] == 14
            and right["depth"] == 15
            and left["radius_upper"] > right["radius_upper"]
            and max(left["lower"], right["lower"]) <= min(left["upper"], right["upper"])
        ):
            raise ValueError("inconsistent refined residual")
        first, second = a["initial_error_range"], b["initial_error_range"]
        if max(first[0], second[0]) > min(first[1], second[1]):
            raise ValueError("inconsistent error bounds")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("parent", type=Path)
    p.add_argument("--stop", type=Path, required=True)
    p.add_argument("--refine", action="store_true")
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    out = REFINED if a.refine else OUT
    if out.exists() and not a.check:
        p.error("use --check to verify saved results")
    data = run(a.parent, a.stop, 15 if a.refine else 14)
    if a.refine:
        compare(load(OUT), data)
    write(data, out, a.check)
