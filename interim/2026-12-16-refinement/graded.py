"""Reallocate Tet10 elements near the intersections of sides and base."""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LAST = HERE.parent / "2026-12-16-convergence"
sys.path.insert(0, str(LAST))
from layers import build

# isort: split
from cell_grid import ref, run_case


def mesh(name):
    level = {"reference": 4, "balanced": 3}.get(name, 2)
    if level in (3, 4):
        bottom = (0.0, 0.0625, 0.5)
        top = (0.5, 0.75, 1.0)
    else:
        bottom = (0.0, 3 / 32, 7 / 32, 12 / 32, 0.5)
        top = (0.5, 0.625, 0.75, 0.875, 1.0)
    m, g, c = build("inward", level, bottom[1], layer_grid=(bottom, top))
    x = np.array(m["nodes"])
    if level == 3:
        # Set corners first then regenerate all midsides from their two
        # endpoints to remove roundoff in the original 1/6 coordinates.
        a = np.array([0, 4, 10, 16, 22, 28, 32]) / 32
        x[:, :2] = np.interp(x[:, :2], np.linspace(0, 1, 7), a)
        heights = np.array([0, 1, 3, 6, 9, 12, 16]) / 32
        low = np.unique(x[x[:, 2] <= 0.5, 2])
        assert len(low) == 13
        x[:, 2] = np.interp(x[:, 2], np.r_[low[::2], 1.0], np.r_[heights, 1.0])
        cids = ref.cells(m)
        for k, (i, j) in enumerate(ref.EDGES, 4):
            x[cids[:, k]] = (x[cids[:, i]] + x[cids[:, j]]) / 2
    if level == 4 or name in ("base", "corner", "align"):
        # Eight vertical intervals per region. The lower block has a
        # finer first interval and a gradual transition up to the seam.
        levels = np.array([0, 1, 2, 4, 6, 8, 10, 13, 16], float) / 32
        low = np.unique(x[x[:, 2] <= 0.5, 2])
        assert len(low) == 17
        ticks = np.interp(np.arange(17), np.arange(0, 17, 2), levels)
        x[:, 2] = np.interp(x[:, 2], np.r_[low, 1.0], np.r_[ticks, 1.0])
    if level == 2:
        a = {
            "edge": 3 / 16,
            "mild": 7 / 32,
            "tight": 5 / 32,
            "base": 3 / 16,
            "corner": 5 / 32,
            "align": 1 / 8,
        }[name]
        x[:, :2] = np.interp(
            x[:, :2], [0.0, 0.25, 0.5, 0.75, 1.0], [0.0, a, 0.5, 1 - a, 1.0]
        )
    cells = ref.cells(m)
    for k, (i, j) in enumerate(ref.EDGES, 4):
        np.testing.assert_array_equal(
            2 * x[cells[:, k]], x[cells[:, i]] + x[cells[:, j]]
        )
    m["nodes"] = x.tolist()
    return m, g, c


if __name__ == "__main__":
    exe, root = map(Path, sys.argv[1:3])
    for label in sys.argv[3:]:
        run_case(exe, root, label, mesh(label))
