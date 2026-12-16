"""Certify a post-857 endpoint, without updating its prescribed correction."""

import argparse
import hashlib
import json
import sys
import time
from fractions import Fraction
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-convergence"))
sys.path.insert(0, str(HERE.parent / "2026-12-12-contact-trace"))

import branch_integral
import chain_balance as c
import direction_balance as db
import fast_chain
import patch_response
import project_center
from jump_bounds import paired_response
from slip_chain import controls
from slip_space import chain_to
from transport_response import endpoint_operator

FIELDS = {
    (858, "plus"): "49f9d3a09a2578f26400da97ce3d78334615f17da66798754e6ec67edb953881",
    (858, "minus"): "e9041af9fe9acacf3dda90e6df21262e5dda9641052df4ae03149fec169e649d",
    (859, "plus"): "3b2d6ddf7c46703db11e261c43a73fc42d19955288338c3fccee25abe06739c4",
    (859, "minus"): "a9cf560bf1144a4169679c76bad951556e99c5873ad122b17b77780dd3461b37",
    (860, "plus"): "da8869cc35dbc5845a333273ce1bb5e7bf39ea8617d9e21126669ce0cd28fbe6",
    (860, "minus"): "53e60c036745f3a499b3ae8ac05e351f97281789cf4a1468119597417bcb6822",
    (861, "plus"): "d1378086918e9ffff13881d8277f9a617cd2475416062a2e4317f10912f5b66e",
    (861, "minus"): "cff0c21ce0cf9a42d04f0875e5b7bfadef5faa70d4a33baede90c7f25493b26f",
}


def candidate_field(path, step, side):
    with np.load(path, allow_pickle=False) as data:
        u = data["u"][step - 858]
    fingerprint = hashlib.sha256(np.ascontiguousarray(u, dtype="<f8")).hexdigest()
    if u.shape != (750,) or fingerprint != FIELDS[step, side]:
        raise ValueError("different displacement field")
    return u, fingerprint


def run(base, path, side, stop, workers, depth, step=858):
    begin = time.monotonic()
    u, fingerprint = candidate_field(path, step, side)
    g = c.geometry()
    layout = c.sources(g, side)[3:6]
    history, head = chain_to(step - 1)
    if (
        head
        != {
            858: db.REFINED_857_HASH,
            859: db.FIXED_858_HASH,
            860: db.FIXED_859_HASH,
            861: db.FIXED_860_HASH,
        }[step]
    ):
        raise ValueError("different prefix")
    entry = []
    key, support, total, raw, prior_blocks, v = c.start(
        g, side, base, step, history, layout, entry=entry
    )
    cert = db.certificate(step)[side]
    if cert["record"] != key:
        raise ValueError("different record")
    transfer = db.checked_transport(base, step, head)
    incoming = db.apply_transport(transfer, side, db.attenuate(total, cert["rate_ppb"]))
    free = np.isnan(g.constraint)
    np.testing.assert_array_equal(u[~free], v[~free])
    ticks = np.rint((u[free] - v[free]) * c.ATTO).astype(np.int64).tolist()
    candidate, _ = c.move(v, free, ticks)
    diff = float(np.max(abs(candidate - u)))
    print(
        side,
        "starting",
        max(map(abs, ticks)),
        diff,
        round(time.monotonic() - begin, 1),
        flush=True,
    )
    response = c.Response(*c.compliance(g, layout))
    operator = partial(
        endpoint_operator,
        blocks=entry + raw + [controls(v, layout)],
        ix=layout[2],
        step=step,
    )
    box = partial(
        patch_response.enclosure,
        paired=paired_response(g, layout, response.verified),
        area_operator=operator,
    )

    def progress(level, n, rows):
        print(
            side,
            level,
            len(rows),
            n,
            sum(r[0] for r in rows),
            round(time.monotonic() - begin, 1),
            flush=True,
        )

    coverage = {858: Fraction(2, 3), 859: Fraction(4, 5)}.get(step, Fraction(19, 20))
    if step == 861 and depth == 14:
        coverage = Fraction(1, 4)
    with TemporaryDirectory() as folder:
        exe, executor = fast_chain.build_fast(Path(folder))
        row = c.solve(
            g,
            c.integers(g.k),
            layout,
            response,
            exe,
            stop,
            (key, support, incoming, raw, prior_blocks, v),
            (9, 9, depth),
            fixed_ticks=ticks,
            contact_box=box,
            patch_loads=True,
            separate_loads=True,
            gram_loads=True,
            fine_projection=True,
            mixed_force=True,
            refine_unresolved=True,
            center_bound=project_center.projected,
            integrator=partial(
                branch_integral.integrate,
                workers=workers,
                stop=stop,
                progress=progress,
                coverage=coverage,
            ),
        )
    if step >= 859:
        row["selection_coverage"] = [coverage.numerator, coverage.denominator]
    db.accumulate(row, total, incoming)
    row["transport"] = transfer[side]
    print(side, row["after"], row["factor_ppb"], flush=True)
    return {
        "step": step,
        "source": fast_chain.REFERENCE,
        "executor": executor,
        "prior": head,
        "direction": db.direction_for(step),
        "elastic": c.STRESS,
        "weight_depth": c.WEIGHT_DEPTH,
        "units": c.ATTO,
        "angular": db.ANGULAR,
        "input_sha256": fingerprint,
        "roundoff_m": diff,
        "side": side,
        "sides": {side: row},
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("base", type=Path)
    cli.add_argument("data", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("--step", type=int, choices=(858, 859, 860, 861), default=858)
    cli.add_argument("--depth", type=int, choices=(12, 13, 14), default=13)
    cli.add_argument("--workers", type=int, choices=range(1, 9), default=6)
    a = cli.parse_args()
    if a.out.exists():
        cli.error("choose a fresh output")
    d = run(
        a.base,
        a.data / ("surface-" + a.side + ".npz"),
        a.side,
        a.out.with_suffix(".stop"),
        a.workers,
        a.depth,
        a.step,
    )
    with a.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(d, f, allow_nan=False, indent=2)
        f.write("\n")
    if d["sides"][a.side]["after"]["status"] != "below":
        raise SystemExit("unresolved contact force")
