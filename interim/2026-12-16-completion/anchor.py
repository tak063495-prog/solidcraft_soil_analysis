"""Extract the exact recorded corrections at increments 830 through 857."""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = HERE.parent / "2026-12-16-refinement"
sys.path.insert(0, str(R))

from contact import c, require, trace

sys.path.insert(0, str(HERE.parent / "2026-12-16-convergence"))
from correct import readmodel
from slip_space import chain_to, db, saved


def anchor(root, side):
    history, head = chain_to(857)
    require(head == db.REFINED_857_HASH, "unexpected incoming history")
    g = c.geometry()
    _, _, u, ids, other, ix, *_ = c.sources(g, side)
    free = np.isnan(g.constraint)
    key, raw = saved(root, side, 6, ix, u, free)
    data = []
    for step in range(830, 858):
        item = history[step]["sides"][side]
        require(step == 830 or item["record"] == key, "record")
        field, _delta = c.move(raw[step - 1], free, item["correction"])
        require(
            item["after"]["status"] == "below" and item["after"]["upper"] < 10**8,
            "uncertified step",
        )
        data.append(field)
    fields = np.array(data)
    return fields, trace(fields, ids, other)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    for side in ("plus", "minus"):
        model = readmodel(root, side)
        fields, z = anchor(root.parent, side)
        np.testing.assert_array_equal(
            fields[:, ~model["free"]], model["fields"][829:857, ~model["free"]]
        )
        np.savez(root / (side + "857"), side=side, range=[830, 857], fields=fields, z=z)
