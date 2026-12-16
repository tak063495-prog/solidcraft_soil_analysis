import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = HERE.parent / "2026-12-16-refinement"
sys.path.insert(0, str(R))

from contact import c, require

sys.path.insert(0, str(HERE.parent / "2026-12-16-convergence"))

from coupled_gain import coupled
from jump_bounds import force_box
from slip_chain import controls
from slip_space import chain_to, db, saved
from transport_response import B, compliance, endpoint_operator, paired_response, pm


def calculate(root, side):
    start = 858
    g = c.geometry()
    _, _, u, *rest = c.sources(g, side)
    _ids, _other, ix = layout = rest[:3]
    history, head = chain_to(start - 1)
    free = np.isnan(g.constraint)
    key, raw = saved(root, side, 6, ix, u, free)
    require(head == db.REFINED_857_HASH, "wrong prefix")
    entry = []
    record, support, _total, sequence, _, v = c.start(
        g, side, root / "duffy-balanced6", start, history, layout, entry=entry
    )
    require(key == record and np.array_equal(raw[start - 1], v), "wrong path")
    blocks = [controls(row, layout) for row in raw[828:start]]
    np.testing.assert_array_equal(entry + sequence + [controls(v, layout)], blocks)
    paired = paired_response(g, layout, compliance(g, layout)[0])
    radial, unit = endpoint_operator(support, paired, blocks=blocks, ix=ix, step=start)
    full, den = pm.operator(support, paired, metric=coupled)
    require(unit == den * B, "unexpected unit")
    print(side, len(support.cells), flush=True)
    result = {
        "step": start,
        "record": record,
        "prior": head,
        "active_cells": len(support.cells),
        "operators": {},
    }
    for name, m, d in (("coupled", full, den), ("radial", radial, den * B)):
        vals = np.linalg.eigvals(np.asarray(m / d, float))
        # Numerical roots are diagnostic only. Integer inequalities below
        # certify an upper bound (and, for positive weights, a lower one).
        z = np.ones(25, dtype=object) * 10**25
        for i in range(100):
            z = (m @ z + d - 1) // d
        live = z > 0
        n = (m @ z) * 10**12
        div = z * d
        low = int(min((n[live] // div[live]).flat))
        high = int(max(((n[live] + div[live] - 1) // div[live]).flat))
        item = {
            "lower": low,
            "upper": high,
            "scale": 10**12,
            "positive": int(live.sum()),
            "weights": z.tolist(),
            "numerator": m.tolist(),
            "denominator": d,
        }
        if high < 10**12:
            _box, r, it = force_box(np.full(25, 10**7, object), m, d)
            item["example_rate_ppb"] = int(r)
            item["example_iterations"] = int(it)
        result["operators"][name] = item
        print(side, name, abs(vals).max(), low, high, flush=True)
    return result


if __name__ == "__main__":
    root, output = map(Path, sys.argv[1:])
    for side in ("plus", "minus"):
        result = calculate(root, side)
        with (output / (side + "-operator.json")).open(
            "x", encoding="utf8", newline="\n"
        ) as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")
