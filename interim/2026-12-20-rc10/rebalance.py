"""Promote a shifted binary64 trial to the integer displacement history.

Reconstruct the exact linear force at the rounded field. Include the
nonlinear change of slip in both the force bound and the invariant box.
Only the error about the new center is a new term of the next history.
"""

import argparse
import hashlib
import json
from fractions import Fraction
from functools import partial
from pathlib import Path

import numpy as np
from moments import HERE, c, chain_to, controls, require

# isort: split
from chain_bounds import ATTO, up
from endpoint import (
    db,
    endpoint_operator,
    paired_response,
    patch_response,
    project_center,
    replay,
)
from feedback_857 import records, verified
from recenter import projected

PREVIOUS = HERE


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def solve(work, base, side):
    previous, head = chain_to(879)
    path = work / f"ep880{side}.json"
    lock = c.load(PREVIOUS / "diagnostic.json")
    require(digest(path) == lock["sides"][side]["sha256"] and lock["prior"] == head)
    doc = c.load(path)
    old = doc["sides"][side]
    source = verified(c.load(records(880)[0]), 880)[side]
    require(source == old["transport"] and old["incoming"] == source["incoming"])
    prior = np.asarray(source["incoming"], object)
    g = c.geometry()
    free = np.isnan(g.constraint)
    layout = c.sources(g, side)[3:6]
    entry = []
    key, support, total, raw, history, v = c.start(
        g, side, base, 880, previous, layout, entry=entry
    )
    require(key == old["record"] and head == doc["prior"] == db.FIXED_879_HASH)
    u, _ = c.move(v, free, old["correction"])
    witness = []
    rows, radii = replay(
        None,
        history + [controls(u, layout)],
        14,
        19,
        folder=work,
        step=880,
        side=side,
        gram=True,
        compare=True,
        extended=True,
        depth=5,
        witness=witness,
        indices=layout[2],
    )
    baseline = c.sticking(g, c.integers(g.k), layout, u)
    values, unit, error, scale = c.residual(g, baseline, rows, layout, 19)
    radius = min(error, radii[0][1], radii[1][1])
    ref = u.copy()
    response = c.Response(*c.compliance(g, layout))
    ref[free] -= response.step((values, unit, radius, scale))
    ticks = [
        round((Fraction(y) - Fraction(x)) * c.ATTO)
        for x, y in zip(v[free], ref[free], strict=True)
    ]
    candidate, _ = c.move(v, free, ticks)
    require(max(abs(candidate - ref)) < 1e-18)
    force_hash = hashlib.sha256(ref.astype("<f8").tobytes()).hexdigest()
    both, h = c.integers(np.stack([u[free], candidate[free], v[free]]))
    shift = both[0] - both[1]
    change = up(max(abs(both[1] - both[2])) * ATTO, h)
    width = up(max(abs(shift)) * ATTO, h)
    require(change + width < c.BOX * ATTO)
    matrix, den, _ = response.verified
    corrected = values * (h * den) - (matrix @ shift) * unit
    result = corrected, unit * h * den, radius, scale
    blocks = entry + raw + [controls(v, layout)]
    delta = projected(blocks, support, free, layout, shift, h)
    carry = prior + delta
    after = c.tighten(
        c.describe(result, carry), result, free, layout, carry, witness, refine=True
    )
    require(0 <= after["lower"] <= after["upper"] < 10**8)
    after.update(
        depth=14,
        last=19,
        visits=sum(x[0] for x in rows),
        combined_history_shift_upper=after["history_upper"],
        history_upper=source["history_upper"],
    )
    print("force", side, after, flush=True)
    center, loads, signed = response.signed_defect(result)
    terms = {
        "center": center,
        "radius": radius,
        "prior": carry,
        "quadrature": witness[0],
        "projected": project_center.projected(support, free, layout, signed),
    }
    defect = center + loads + response.apply(carry)
    audit = {}
    area = partial(endpoint_operator, blocks=blocks, ix=layout[2], step=880)
    e, extra, factor, count = patch_response.enclosure(
        defect,
        response,
        support,
        free,
        layout,
        paired=paired_response(g, layout, response.verified),
        area_operator=area,
        terms=terms,
        audit=audit,
    )
    require(0 <= factor < 10**9 and 0 < max(e) <= c.BOX * ATTO - change)
    row = {
        "record": key,
        "possible_cells": len(support.cells),
        "fixed_correction": True,
        "after": after,
        "shift_upper": width,
        "shift_force": delta.tolist(),
        "factor_ppb": factor,
        "iterations": count,
        "defect_upper": max(defect),
        "change_upper": change,
        "corrected_error_upper": max(e),
        "initial_error_range": [max(0, change - 1 - max(e)), change + max(e)],
        "load_bounds": audit,
        "outgoing": (total + extra).tolist(),
        "incoming": prior.tolist(),
        "transport": source,
        "correction": ticks,
    }
    print("box", side, change, max(e), factor, flush=True)
    return {
        "side": side,
        "field": ref[free].tolist(),
        "sha256": force_hash,
        "roundoff_m": float(max(abs(candidate - ref))),
        "row": row,
    }


def join(work):
    data = {s: c.load(work / f"accepted{s}.json") for s in ("plus", "minus")}
    doc = {k: c.load(PREVIOUS / "diagnostic.json")[k] for k in ("step", "prior")}
    for side, item in data.items():
        row = item["row"]
        require(
            item["side"] == side
            and row["after"]["upper"] < 10**8
            and row["after"]["status"] == "below"
            and row["factor_ppb"] < 10**9
            and 0 < row["corrected_error_upper"] <= 10**9 - row["change_upper"]
        )
    return dict(
        **doc,
        source=c.EXTENDED,
        executor=c.EXTENDED,
        direction=db.direction_for(880),
        angular=db.ANGULAR,
        elastic=c.STRESS,
        weight_depth=c.WEIGHT_DEPTH,
        units=ATTO,
        input_sha256={s: data[s]["sha256"] for s in data},
        roundoff_m={s: v["roundoff_m"] for s, v in data.items()},
        sides={s: v["row"] for s, v in data.items()},
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("base", type=Path)
    cli.add_argument("side", choices=("plus", "minus", "join"))
    cli.add_argument("out", type=Path)
    opt = cli.parse_args()
    item = join(opt.work) if opt.side == "join" else solve(opt.work, opt.base, opt.side)
    with opt.out.open("x", newline="\n") as fp:
        json.dump(item, fp, allow_nan=False, sort_keys=True, indent=2)
        fp.write("\n")
