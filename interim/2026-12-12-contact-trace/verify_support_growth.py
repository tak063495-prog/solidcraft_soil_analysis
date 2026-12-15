"""Compare the growing contact union to a full traversal after every step."""

import argparse
from pathlib import Path
from time import process_time

import numpy as np
from chain_balance import (
    BOX,
    HERE,
    STEP,
    Support,
    check_layout,
    coefficients,
    digest,
    geometry,
    load,
    output,
    records,
    sources,
    width,
)
from verify_paired_residual import REFERENCE

TARGET = 854


def compare(parent, stop):
    if digest(output(850)) != REFERENCE:
        raise ValueError("unexpected reference")
    anchor = load(output(850))
    g = geometry()
    free = np.isnan(g.constraint)
    for side in ("plus", "minus"):
        if stop.exists():
            raise InterruptedError("stopped before next path")
        _, _, u, ids, other, ix, *_ = sources(g, side)
        check_layout(g, ids, other, ix)
        layout = ids, other, ix
        meta = load(HERE / "duffy-6" / "comparison.json")["sides"][side]
        record, path, _ = records(parent, side, 6, meta, ix, u, free)
        if record != anchor["sides"][side]["record"]:
            raise ValueError("different history")
        full = Support(ix, reuse=False)
        union = Support(ix)
        plain = fast = 0
        for step in range(STEP, TARGET + 1):
            if stop.exists():
                raise InterruptedError("stopped before next step")
            if step == STEP:
                p, d, _ = coefficients(path[step - 1], *layout)
            else:
                p, d = width(path[step - 2], path[step - 1], layout, BOX)
            t = process_time()
            full.include(p, d)
            plain += process_time() - t
            t = process_time()
            union.include(p, d)
            fast += process_time() - t
            if (
                full.cells != union.cells
                or full.den != union.den
                or not np.array_equal(full.weights, union.weights)
            ):
                raise ValueError((side, step, "different cell union"))
            if (
                step == 850
                and len(union.cells) != anchor["sides"][side]["possible_cells"]
            ):
                raise ValueError("different step 850")
            print(
                side,
                step,
                len(union.cells),
                len(union._full),
                round(plain, 3),
                round(fast, 3),
                flush=True,
            )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("--stop", type=Path, required=True)
    args = cli.parse_args()
    compare(args.parent, args.stop)
