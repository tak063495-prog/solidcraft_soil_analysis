"""Measure the cross terms on a shallow integral of the uncorrected 852 path."""

import argparse
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from branch_integral import integrate
from chain_balance import (
    HERE,
    STEP,
    build,
    check_layout,
    controls,
    describe,
    digest,
    geometry,
    integers,
    load,
    output,
    records,
    residual,
    sources,
    sticking,
)
from paired_residual import tighten

TARGET = 852
REFERENCE = "88f709a827f4fe5ddbd55b45ef5dfd5a11adac93a478ba797ac2d3c680d53d82"


def compare(parent, stop):
    if stop.exists():
        raise InterruptedError("stopped before comparison")
    if digest(output(850)) != REFERENCE:
        raise ValueError("unexpected record for step 850")
    anchor = load(output(850))
    g = geometry()
    free = np.isnan(g.constraint)
    k = integers(g.k)
    with TemporaryDirectory(dir=stop.parent) as tmp:
        exe, code = build(Path(tmp), angular=True)
        if code != anchor["source"]:
            raise ValueError("different integrator")
        for side in ("plus", "minus"):
            if stop.exists():
                raise InterruptedError("stopped before next path")
            _, _, u, ids, other, ix, *_ = sources(g, side)
            check_layout(g, ids, other, ix)
            layout = ids, other, ix
            meta = load(HERE / "duffy-6" / "comparison.json")["sides"][side]
            record, path, _ = records(parent, side, 6, meta, ix, u, free)
            if record != anchor["sides"][side]["record"]:
                raise ValueError("different load path")
            history = [controls(v, layout) for v in path[STEP - 1 : TARGET]]
            if len(history) != 23:
                raise ValueError("incomplete history")
            witness = []
            rows, ((_, four), (_, five)) = integrate(
                exe,
                history,
                6,
                11,
                workers=2,
                depth=5,
                stop=stop,
                indices=ix,
                gram=True,
                compare=True,
                witness=witness,
            )
            base = sticking(g, k, layout, path[TARGET - 1])
            values, unit, error, scale = residual(g, base, rows, layout, 11)
            result = values, unit, min(error, four, five), scale
            assert isinstance(result[2], Fraction)
            prior = np.zeros(25, object)
            baseline = describe(result, prior)
            revised = tighten(baseline, result, free, layout, prior, witness)
            if (
                revised["upper"] >= baseline["upper"]
                or revised["lower"] != baseline["lower"]
            ):
                raise ValueError("unexpected paired upper bound")
            print(
                side,
                sum(r[0] for r in rows),
                len(witness[0][0]),
                revised["center_floor"],
                revised["radius_upper"],
                revised["sum_upper"],
                revised["upper"],
                flush=True,
            )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("--stop", type=Path, required=True)
    args = cli.parse_args()
    compare(args.parent, args.stop)
