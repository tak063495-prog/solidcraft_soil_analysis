"""Plane strain on the 661 benchmark nodes with quadratic serendipity quadrilaterals."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-refinement"))
from advance import Continuation, plane, require


def shape(r, s):
    # First the four corners, then the four corresponding edge midpoints.
    rows = []
    for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
        x, y = a * r, b * s
        rows.append(
            (
                (1 + x) * (1 + y) * (x + y - 1) / 4,
                a * (1 + y) * (2 * x + y) / 4,
                b * (1 + x) * (2 * y + x) / 4,
            )
        )
    rows.extend(
        [
            ((1 - r * r) * (1 - s) / 2, -r * (1 - s), -(1 - r * r) / 2),
            ((1 - s * s) * (1 + r) / 2, (1 - s * s) / 2, -s * (1 + r)),
            ((1 - r * r) * (1 + s) / 2, -r * (1 + s), (1 - r * r) / 2),
            ((1 - s * s) * (1 - r) / 2, -(1 - s * s) / 2, -s * (1 - r)),
        ]
    )
    return np.array(rows)


def grid(nx, nz):
    require(
        nx > 0 and nz > 0 and nx % 20 == 0 and nz % 10 == 0,
        "all reference nodes must be present",
    )
    points = []
    ids = {}
    for j in range(nz * 2 + 1):
        z = 5 * j / nz
        for i in range(0, nx * 2 + 1, 1 + j % 2):
            ids[i, j] = len(points)
            points.append(((32 - 2 * z) * i / (2 * nx), z))
    delta = [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)]
    cells = [
        [ids[2 * i + a, 2 * j + b] for a, b in delta]
        for j in range(nz)
        for i in range(nx)
    ]
    return np.array(points), np.array(cells)


class Quad(Continuation):
    def __init__(self, nx, nz, order):
        require(order in (2, 3, 4), "unknown integration rule")
        self.diagonal = f"q8-{nx}-{nz}-{order}"
        self.coords, self.cells = grid(nx, nz)
        self.free = np.column_stack(
            [
                (self.coords[:, 0] != 0) & (self.coords[:, 1] != 0),
                self.coords[:, 1] != 0,
            ]
        ).ravel()
        x, w = np.polynomial.legendre.leggauss(order)
        table = np.stack([shape(r, s) for r in x for s in x])
        positions = self.coords[self.cells]
        jac = positions.transpose(0, 2, 1)[:, None] @ table[None, :, :, 1:]
        weight = np.linalg.det(jac) * np.outer(w, w).ravel()
        require(weight.min() > 0 and abs(weight.sum() - 220) < 1e-9, "wrong area")
        self.w = weight.reshape(-1, 1)
        d = table[None, :, :, 1:] @ np.linalg.inv(jac)
        b = np.zeros((*weight.shape, 3, 16))
        b[:, :, 0, ::2] = -d[:, :, :, 0]
        b[:, :, 1, 1::2] = -d[:, :, :, 1]
        b[:, :, 2, ::2] = -d[:, :, :, 1]
        b[:, :, 2, 1::2] = -d[:, :, :, 0]
        dofs = (self.cells[:, :, None] * 2 + np.arange(2)).reshape(-1, 16)
        mat = sparse.csr_matrix(
            (
                b.ravel(),
                np.repeat(dofs, 3 * order**2, axis=0).ravel(),
                np.arange(0, b.size + 1, 16),
            ),
            shape=(b.size // 16, self.coords.size),
        )
        mat.eliminate_zeros()
        self.B = mat[:, self.free]
        self.BT = self.B.T.tocsr()
        body = np.zeros_like(self.coords)
        np.add.at(body[:, 1], self.cells, -20 * (weight @ table[:, :, 0]))
        require(abs(body.sum() + 4400) < 1e-8, "wrong force")
        self.load = body.ravel()[self.free]
        self.norm = np.linalg.norm(self.load)
        ref = json.loads(
            (plane.ROOT / "tests/data/griffiths_2d_reference.json").read_bytes()
        )
        loc = np.array([row[1:3] for row in ref["nodes"]])
        lookup = {
            tuple(v): i for i, v in enumerate(np.rint(self.coords * 1e6).astype(int))
        }
        self.ids = np.array([lookup[tuple(k)] for k in np.rint(loc * 1e6).astype(int)])
        np.testing.assert_allclose(self.coords[self.ids], loc, rtol=0, atol=1e-12)
        self.target = np.array(ref["displacement_xz_m"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("out", type=Path)
    for key, default in (
        ("nx", 20),
        ("nz", 10),
        ("order", 3),
        ("steps", 16),
        ("budget", 1200),
        ("limit", 36),
        ("minimum", 65536),
    ):
        cli.add_argument("--" + key, type=int, default=default)
    cli.add_argument("--mode", choices=("direct", "both", "damped"), default="direct")
    cli.add_argument("--prefix", type=Path)
    cli.add_argument("--keep", type=int, default=0)
    opt = cli.parse_args()
    require(
        not opt.out.exists() and 1 <= opt.steps <= opt.minimum, "invalid configuration"
    )
    require(opt.keep >= 0 and bool(opt.keep) == bool(opt.prefix), "incomplete restart")
    opt.factor = 1.35
    opt.midpoints = False
    opt.growth = 2.0
    if Quad(opt.nx, opt.nz, opt.order).run(opt) != 1:
        raise SystemExit("incomplete Q8 path")
