"""Compare only the signed central term at low depth on the original 851 paths."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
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
    integrate,
    load,
    output,
    records,
    residual,
    sources,
    sticking,
    width,
)
from project_center import projected
from verify_coupled_gain import REFERENCE

TARGET = 851


def compare(parent, stop):
    if stop.exists():
        raise InterruptedError("stopped before comparison")
    if digest(output(849)) != REFERENCE:
        raise ValueError("different reference history")
    anchor = load(output(849))
    g = geometry()
    free = np.isnan(g.constraint)
    k = integers(g.k)
    with TemporaryDirectory(dir=stop.parent) as tmp:
        exe, code = build(Path(tmp), angular=True)
        if code != anchor["source"]:
            raise ValueError("different integrator")
        for side in ("plus", "minus"):
            _, _, u, ids, other, ix, *_ = sources(g, side)
            check_layout(g, ids, other, ix)
            layout = ids, other, ix
            response = Response(*compliance(g, layout))
            meta = load(HERE / "duffy-6" / "comparison.json")["sides"][side]
            record, path, _ = records(parent, side, 6, meta, ix, u, free)
            if record != anchor["sides"][side]["record"]:
                raise ValueError("different load path")
            support = Support(ix)
            p, d, _ = coefficients(path[STEP - 1], *layout)
            support.include(p, d)
            for j in range(STEP, TARGET):
                if stop.exists():
                    raise InterruptedError("stopped before next support")
                support.include(*width(path[j - 1], path[j], layout, BOX))
            history = [controls(v, layout) for v in path[STEP - 1 : TARGET]]
            if stop.exists() or len(history) != 22:
                raise InterruptedError("stopped before integral or incomplete path")
            rows = integrate(exe, history, 6, 11)
            base = sticking(g, k, layout, path[TARGET - 1])
            result = residual(g, base, rows, layout, 11)
            center, loads, signed = response.signed_defect(result)
            np.testing.assert_array_equal(response.defect(result), center + loads)
            old = support.force(center, free, ids, other)
            new = projected(support, free, layout, signed)
            chosen = np.minimum(old, new)
            if min(new) < 0 or not np.any(new < old):
                raise ValueError("invalid comparison")
            print(
                side,
                len(support.cells),
                sum(r[0] for r in rows),
                int(sum(new < old)),
                sum(old),
                sum(chosen),
                flush=True,
            )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("--stop", type=Path, required=True)
    args = cli.parse_args()
    compare(args.parent, args.stop)
