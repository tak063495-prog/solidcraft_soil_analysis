"""Promote a shifted binary64 trial to the integer displacement history.

Reconstruct the exact linear force at the rounded field. Include the
nonlinear change of slip in both the force bound and the invariant box.
Only the error about the new center is a new term of the next history.
"""

import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from moments import c, chain_to, controls, provisional, require

# isort: split
from chain_bounds import ATTO, up
from endpoint import (
    db,
    paired_response,
    patch_response,
    project_center,
    replay,
)
from feedback_857 import records, verified
from recenter import projected

# isort: split
from dual import SCALE, norms, orient
from paired_inverse import enclosure
from products import certified_weights
from terminal import fingerprint


def operators(path, blocks, ix, cells, side, key, head, audit):
    term = c.load(path)
    require(
        term["step"] == 881
        and term["side"] == side
        and term["record"] == key
        and term["prior"] == head
        and term["inputs"] == fingerprint(blocks, ix, 881, cells)
    )
    C = orient(np.asarray(term["center"], object))
    E = np.asarray(term["radius"], object)
    op = norms(C) + E
    audit.update(terminal_sha256=digest(path), direct_ppb=certified_weights(op)[0])

    def area(support, paired):
        return op, SCALE

    def solve_box(first, matrix, den):
        require(matrix is op and den == SCALE)
        # Test the two global force conventions separately. Keep a full
        # integer unit of slack for a strict inward bound.
        rate, box = enclosure(C, E, first + 1)
        audit.update(signed_load=first.tolist(), signed_box=box.tolist(), signs=2)
        return box, rate, 2

    return area, solve_box


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def solve(work, base, surf, side):
    previous, head = chain_to(880)
    source = verified(c.load(records(881)[0]), 881)[side]
    prior = np.asarray(source["incoming"], object)
    g = c.geometry()
    free = np.isnan(g.constraint)
    layout = c.sources(g, side)[3:6]
    entry = []
    key, support, total, raw, history, v = c.start(
        g, side, base, 881, previous, layout, entry=entry
    )
    require(key == source["record"] and head == db.FIXED_880_HASH)
    u, src = provisional(surf, side, 881, v, free)
    witness = []
    rows, radii = replay(
        None,
        history + [controls(u, layout)],
        14,
        19,
        folder=work,
        step=881,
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
    initial = values, unit, radius, scale
    before = c.tighten(
        c.describe(initial, prior), initial, free, layout, prior, witness, refine=True
    )
    print("initial", side, before, flush=True)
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
    area, box_solver = operators(
        work / f"term881{side}.json",
        blocks,
        layout[2],
        support.cells,
        side,
        key,
        head,
        audit,
    )
    e, extra, factor, count = patch_response.enclosure(
        defect,
        response,
        support,
        free,
        layout,
        paired=paired_response(g, layout, response.verified),
        area_operator=area,
        box_solver=box_solver,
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
        "initial": before,
        "source_hash": src,
        "field": ref[free].tolist(),
        "sha256": force_hash,
        "roundoff_m": float(max(abs(candidate - ref))),
        "row": row,
    }


def join(work):
    data = {s: c.load(work / f"accepted{s}.json") for s in ("plus", "minus")}
    doc = {"step": 881, "prior": db.FIXED_880_HASH}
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
        direction=db.direction_for(881),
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
    cli.add_argument("surf", type=Path)
    cli.add_argument("side", choices=("plus", "minus", "join"))
    cli.add_argument("out", type=Path)
    opt = cli.parse_args()
    item = (
        join(opt.work)
        if opt.side == "join"
        else solve(opt.work, opt.base, opt.surf, opt.side)
    )
    with opt.out.open("x", newline="\n") as fp:
        json.dump(item, fp, allow_nan=False, sort_keys=True, indent=2)
        fp.write("\n")
