"""Rebuild the bulk operator, constraints and interface from the archived d8 fields."""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = HERE.parent / "2026-12-16-refinement"
sys.path.insert(0, str(R))

from contact import c, condense, require, trace


def create(root, dest, side):
    g = c.geometry()
    clock, _, _, ids, other, ix, *_ = c.sources(g, side)
    c.check_layout(g, ids, other, ix)
    with np.load(root / ("eight" + side + ".npz"), allow_pickle=False) as data:
        fields = data["u"]
    require(
        fields.shape == (4156, 750) and np.isfinite(fields).all(), "invalid d8 path"
    )
    free, stiff, lift, _jump, origin, offset, scale, load = condense(
        g, clock, fields, ids, other
    )
    z = trace(fields, ids, other)
    with (dest / ("model" + side + ".npz")).open("xb") as f:
        np.savez(
            f,
            ix=ix,
            fields=fields,
            free=free,
            stiff=stiff,
            lift=lift,
            origin=origin,
            offset=offset,
            scale=scale,
            load=load,
            z=z,
            ids=ids,
            other=other,
        )


if __name__ == "__main__":
    src, dest = map(Path, sys.argv[1:3])
    for side in sys.argv[3:]:
        require(side in ("plus", "minus"), "direction")
        create(src, dest, side)
