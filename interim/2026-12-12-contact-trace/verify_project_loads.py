"""Compare only the quadrature contribution on a shallow uncorrected 853 history."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from branch_integral import integrate
from chain_balance import (
    BOX,
    HERE,
    STEP,
    Response,
    Support,
    build,
    check_layout,
    coefficients,
    compliance,
    controls,
    digest,
    geometry,
    integers,
    load,
    output,
    records,
    residual,
    sources,
    sticking,
    width,
)
from coupled_gain import coupled
from jump_bounds import force_box, paired_response
from patch_moments import operator
from patch_response import paired_load_bound
from project_loads import projected_loads
from verify_paired_residual import REFERENCE

TARGET = 853


def compare(parent, stop):
    if stop.exists():
        raise InterruptedError("stopped before comparison")
    if digest(output(850)) != REFERENCE:
        raise ValueError("different reference")
    anchor = load(output(850))
    g = geometry()
    free = np.isnan(g.constraint)
    k = integers(g.k)
    layout = sources(g, "plus")[3:6]
    response = Response(*compliance(g, layout))
    paired = paired_response(g, layout, response.verified)
    with TemporaryDirectory(dir=stop.parent) as tmp:
        exe, code = build(Path(tmp), angular=True)
        if code != anchor["source"]:
            raise ValueError("different integrator")
        for side in ("plus", "minus"):
            if stop.exists():
                raise InterruptedError("stopped before next path")
            _, _, u, ids, other, ix, *_ = sources(g, side)
            check_layout(g, ids, other, ix)
            for a, b in zip(layout, (ids, other, ix), strict=True):
                np.testing.assert_array_equal(a, b)
            meta = load(HERE / "duffy-6" / "comparison.json")["sides"][side]
            record, path, _ = records(parent, side, 6, meta, ix, u, free)
            if record != anchor["sides"][side]["record"]:
                raise ValueError("different d6 record")
            support = Support(ix)
            p, d, _ = coefficients(path[STEP - 1], *layout)
            support.include(p, d)
            for j in range(STEP, TARGET):
                if stop.exists():
                    raise InterruptedError("stopped before next support")
                support.include(*width(path[j - 1], path[j], layout, BOX))
            history = [controls(v, layout) for v in path[STEP - 1 : TARGET]]
            if len(history) != 24:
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
            _, _, error, _ = residual(g, base, rows, layout, 11)
            radius = min(error, four, five)
            if stop.exists():
                raise InterruptedError("stopped before quadrature loads")
            op, den = operator(support, paired, metric=coupled)
            prior = np.zeros(25, object)
            old = paired_load_bound(op, den, prior, radius)
            proj, split = projected_loads(op, den, prior, radius, witness[0])
            new = np.minimum(old, np.minimum(proj, split))
            if min(new) < 0 or not np.any(new < old):
                raise ValueError("no tighter bound")
            a, _, _ = force_box(old, op, den)
            b, _, _ = force_box(new, op, den)
            if np.any(b > a):
                raise ValueError("larger response")
            print(
                side,
                len(support.cells),
                sum(r[0] for r in rows),
                len(witness[0][0]),
                sum(old),
                sum(proj),
                sum(split),
                sum(new),
                int((new < old).sum()),
                int((new < np.minimum(old, proj)).sum()),
                sum(a),
                sum(b),
                flush=True,
            )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("--stop", type=Path, required=True)
    args = cli.parse_args()
    compare(args.parent, args.stop)
