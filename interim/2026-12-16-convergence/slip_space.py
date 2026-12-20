"""Enclose C-02 slip in space against the continuous-contact equilibrium boxes."""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-12-contact-trace"))
import chain_balance as chain
import direction_balance as db
import direction_bound as direction
from normal_rational import basis, split
from radial_integrals import (
    D,
    U,
    X,
    Y,
    accumulate,
    active,
    require,
    squared_totals,
    step,
)

BASE = 5
EXTRA = 1 << 15
FIRST = 830
LAST = max(db.FIXED_FILES)
BANDS = ((830, 832, 10), (833, 840, 8), (841, LAST, 7))
CROSS = chain.output(836).with_name("angular-836.json")


def chain_to(last):
    require(830 <= last <= LAST, "outside verified prefix")
    source = direction.source()["source"]
    require(chain.digest(CROSS) == db.ANGULAR, "wrong angular source")
    history, head = chain.predecessors(
        last + 1,
        source,
        angular=chain.load(CROSS)["source"],
        replacements=db.prior_files(last + 1),
    )
    history[FIRST] = chain.load(chain.REFINED)
    for j in range(FIRST, last + 1):
        record = history[j]
        require(
            record["step"] == j
            and record["units"] == chain.ATTO
            and set(record["sides"]) == {"plus", "minus"},
            "mismatched steps",
        )
        for row in record["sides"].values():
            require(
                row["after"]["status"] == "below" and row["after"]["upper"] < 10**8,
                "not balanced",
            )
            require(
                row["corrected_error_upper"] > 0
                and row["corrected_error_upper"] + row["change_upper"] <= 10**9,
                "outside displacement box",
            )
    return history, head


def restrictions():
    root, denom = basis()[0]
    maps = root.astype(np.int64)[None]
    sub = split().astype(np.int64)
    require(sub.min() == 0 and np.all(sub.sum(axis=-1) == 16), "invalid subdivision")
    require(int(abs(root).max()) * 16**BASE * 15 < 2**62, "large basis")
    for _ in range(BASE):
        maps = (sub @ maps[:, None]).reshape(-1, 15, 15)
    return abs(maps).sum(axis=2), denom * 16**BASE


def centers(v, layout):
    # First transform and rotate the exact binary64 nodal jumps. Quantize
    # at higher precision to pay for the five restrictions only once.
    p, q, kind = chain.coefficients(v, *layout)
    require(kind == "compression" and X**2 + Y**2 == D**2, "wrong frame")
    x, y, z = p.transpose(1, 0, 2)
    h = np.stack((X * x + Y * y, X * y - Y * x, D * z), axis=1) * (U * EXTRA) // (q * D)
    require(
        all(type(k) is int and abs(k) < 2**55 for k in h.flat), "unsafe restriction"
    )
    a = h.astype(np.int64)
    sub = split().astype(np.int64).transpose(0, 2, 1)
    for _ in range(BASE):
        a = ((a[:, None] @ sub) >> 4).reshape(-1, 3, 15)
    return a


def boxes(a, b, radius, weights):
    # Each face jump uses two independent nodal vectors. A corrected
    # equilibrium displacement is enclosed componentwise, before rotation.
    mag, den = weights
    scale = den * chain.ATTO * D
    tick = 2 * radius * (abs(X) + abs(Y)) * U * EXTRA
    pad = (mag.astype(object) * tick + scale - 1) // scale
    require(pad.max() < 2**48, "large uncertainty")
    e = np.tile(pad.astype(np.int64), (2, 1))[:, None, :]
    lo = np.stack([a, b - e], axis=1)
    require(np.max(abs(lo)) < 2**56, "unsafe narrow restriction")
    return lo, 2 * e.max(axis=(1, 2)) + BASE + 1


def narrow(values, levels):
    # Dyadic restriction is a convex combination. Keep guard bits through
    # the last subdivision, then pay one outward rounding for the conversion.
    require(0 <= levels <= 7 and abs(values).max() < 2**56, "unsafe subdivision")
    maps = split().astype(np.int64).transpose(0, 2, 1)
    for _ in range(levels):
        values = ((values.reshape(-1, 1, 6, 15) @ maps) >> 4).reshape(-1, 2, 3, 15)
    return values // EXTRA


def saved(base, side, depth, ix, u, free):
    meta = (
        None
        if depth == "p8"
        else chain.load(chain.HERE / f"duffy-{depth}" / "comparison.json")["sides"][
            side
        ]
    )
    name = base / f"duffy-balanced{depth}"
    return chain.records(name, side, depth, meta, ix, u, free)[:2]


def inputs(base, side, last, depths):
    history, head = chain_to(last)
    g = chain.geometry()
    clock, _, u, ids, other, ix, *_ = chain.sources(g, side)
    layout = ids, other, ix
    chain.check_layout(g, *layout)
    free = np.isnan(g.constraint)
    require(
        np.all(clock[FIRST - 2 : last, 0] == 1)
        and np.all(clock[FIRST - 2 : last, 2] == 5e-5),
        "unexpected shear stage",
    )
    key, raw = saved(base, side, 6, ix, u, free)
    centers_by_step = {}
    for j in range(FIRST - 1, last + 1):
        center = raw[j - 1]
        radius = 0
        if j >= FIRST:
            row = history[j]["sides"][side]
            if j > FIRST:
                require(row["record"] == key, "wrong saved path")
            center, delta = chain.move(center, free, row["correction"])
            require(
                math.ceil(delta * chain.ATTO) == row["change_upper"], "different center"
            )
            radius = row["corrected_error_upper"]
        centers_by_step[j] = centers(center, layout), radius
    weights = restrictions()
    for depth in depths:
        name, v = (key, raw) if depth == 6 else saved(base, side, depth, ix, u, free)
        frames = {
            j: boxes(centers(v[j - 1], layout), b, r, weights)
            for j, (b, r) in centers_by_step.items()
        }
        yield depth, frames, {"stored": name, "base": key, "chain": head}


def interval(lower, upper, ref_low, ref_high):
    require(0 <= lower <= upper and 0 < ref_low <= ref_high, "no positive reference")
    return {
        "lower_ppb": math.isqrt(lower * 10**18 // ref_high),
        "upper_ppb": math.isqrt(upper * 10**18 // ref_low) + 1,
        "status": "below"
        if upper * 10**6 <= ref_low
        else "exceeds"
        if lower * 10**6 > ref_high
        else "unresolved",
    }


def band(frames, first, last, depth):
    # The same cells cover the *entire* history to this endpoint.
    uncertainty = np.maximum.reduce([frames[j][1] for j in range(FIRST - 1, last + 1)])
    width = 1 + math.ceil(int(uncertainty.max()) / EXTRA)
    flags = np.zeros(2 * 4**BASE, bool)
    for j in range(FIRST - 1, last + 1):
        flags |= active(frames[j][0] // EXTRA, width)
    keep = np.flatnonzero(flags)
    require(0 < len(keep) and BASE <= depth <= 12, "invalid band")
    count = 4 ** (depth - BASE)
    size = max(1, 16384 // count)
    sums = {
        j: [(0,) * 4, np.zeros((2, 2, 2), np.int64)] for j in range(first, last + 1)
    }
    pad = 1 + math.ceil((int(uncertainty[keep].max()) + depth - BASE) / EXTRA)
    for pos in range(0, len(keep), size):
        ids = keep[pos : pos + size]
        old = state = None
        for j in range(FIRST - 1, last + 1):
            f = narrow(frames[j][0][ids], depth - BASE)
            state = step(f, pad, old, state)
            old = f
            if j < first:
                continue
            sq, vec = accumulate(state, f, pad)
            sums[j][0] = tuple(a + b for a, b in zip(sums[j][0], sq, strict=True))
            sums[j][1] += vec
    for j, (sq, vec) in sums.items():
        signed = squared_totals(vec)
        yield {
            "step": j,
            "depth": depth,
            "active_parents": len(keep),
            "width": pad,
            "squares": list(sq),
            "signed_squares": list(signed),
            "field": interval(*sq),
            "signed": interval(*signed),
        }


def refine(fields, row):
    """Resolve overlap, and confirm an overrun at an independent finer depth."""
    j = row["step"]
    while row["depth"] < 12:
        unclear = False
        confirm = False
        for key in ("field", "signed"):
            status = row[key]["status"]
            unclear |= status == "unresolved"
            confirm |= (
                j >= 858
                and status == "exceeds"
                and row.get("coarse", {}).get(key, {}).get("status") != "exceeds"
            )
        if not (unclear or confirm):
            break
        depth = min(12, row["depth"] + (2 if confirm else 1))
        deeper = next(band(fields, j, j, depth))
        require(deeper["step"] == j and deeper["depth"] == depth, "wrong refinement")
        for key in ("field", "signed"):
            x, y = row[key], deeper[key]
            require(
                max(x["lower_ppb"], y["lower_ppb"])
                <= min(x["upper_ppb"], y["upper_ppb"]),
                "disjoint refinements",
            )
        deeper["coarse"] = row
        row = deeper
    return row


def run(root, side, last, depths):
    result = {}
    for depth, fields, source in inputs(root, side, last, depths):
        rows = []
        bands = BANDS
        if depth == 4:
            bands = ((830, 830, 11), (831, 832, 10), *BANDS[1:])
        if depth == "p8":
            bands = ((830, 832, 10), (833, 845, 9), (846, LAST, 7))
        for a, b, d in bands:
            if a > last:
                break
            for row in band(fields, a, min(b, last), d):
                rows.append(refine(fields, row))
            print(
                side,
                depth,
                a,
                rows[-1]["step"],
                rows[-1]["active_parents"],
                rows[-1]["width"],
                max(x["field"]["upper_ppb"] for x in rows),
                flush=True,
            )
        result[str(depth)] = {"source": source, "steps": rows}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("side", choices=["plus", "minus"])
    parser.add_argument("dest", type=Path)
    parser.add_argument("--last", type=int, default=856)
    parser.add_argument("--paths", nargs="+", default=["p8", "4", "5", "6"])
    opt = parser.parse_args()
    data = run(
        opt.base, opt.side, opt.last, [int(k) if k != "p8" else k for k in opt.paths]
    )
    with opt.dest.open("x", encoding="utf8", newline="\n") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")
