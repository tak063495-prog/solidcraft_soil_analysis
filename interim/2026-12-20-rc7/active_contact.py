"""Solve the closed C-02 shear stage from prescribed displacements.

Integrate the sticking part once. Reassemble only the nonlinear slip term
on cells that might have slipped. The reference solution is never a Newton
seed. A separate full quadrature pass checks all free equations.
"""

import argparse
from pathlib import Path

import numpy as np
from attribution import sp
from normal_load import MASS, ROOT
from normal_rational import split
from secant import KN, KT, RATIO, advance, secant
from traction_replay import material
from traction_rule import grid_rule

require = sp.require


def maps(ix, depth):
    # Match the child-major order in grid_rule, then concatenate the faces.
    transform = ROOT[None]
    for _ in range(depth):
        transform = ((np.asarray(split(), float) / 16)[:, None] @ transform).reshape(
            -1, 15, 15
        )
    return np.concatenate([transform @ np.eye(25)[index] for index in ix])


def mass(ix):
    m = np.zeros((25, 25))
    for index in ix:
        m[np.ix_(index, index)] += 0.5 * ROOT.T @ MASS
    return m


def active(control, y, old):
    coeff = control @ y.reshape(25, 3)
    require(np.max(coeff[:, :, 2]) < 0, "requires closed faces")
    margin = np.linalg.norm(coeff[:, :, :2], axis=2) + RATIO * coeff[:, :, 2]
    # The convex cone contains the cell if all control points are strictly
    # inside it and no slip is inherited. This only predicts the work set.
    return old | np.any(margin >= -1e-13, axis=1)


def problem(side, depth):
    c = sp.chain
    g = c.geometry()
    clock, _, data, ids, other, ix, _xy, hashes = c.sources(g, side)
    free = np.isnan(g.constraint)
    E = np.kron(np.eye(250)[ids] - np.eye(250)[other], np.eye(3))
    require(np.all(E[:, ~free] == 0) and free.sum() == 600, "not two free faces")
    shape, w = grid_rule(depth, ix)
    M = mass(ix)
    np.testing.assert_allclose(shape.T @ (w[:, None] * shape), M, rtol=0, atol=4e-14)
    h = maps(ix, depth)
    require(len(h) * 36 == len(shape), "unexpected quadrature")
    # Keep only the prescribed columns from the input trajectory.
    fixed = np.zeros((len(clock), len(free)))
    fixed[:, ~free] = data.reshape(len(clock), -1)[:, ~free]
    return g, clock, E, free, shape, w, h, M, fixed, hashes


def correction(shape, weight, jump, slip):
    updated, _, state = advance(shape @ jump.reshape(25, 3), slip)
    force = np.zeros((25, 3))
    force[:, :2] = shape.T @ (weight[:, None] * updated)
    jac = np.zeros((25, 3, 25, 3))
    # Sticking points carry memory but have no slip-increment derivative.
    # Use six weighted matrix products instead of the large 4-index contraction.
    live = state[-1] > 0
    if np.any(live):
        moving = tuple(t[live] for t in state)
        derivative = secant(moving, moving)
        h = shape[live]
        w = weight[live]
        for i in range(2):
            for j in range(3):
                jac[:, i, :, j] = h.T @ ((w * derivative[:, i, j])[:, None] * h)
    return updated, force.ravel(), jac.reshape(75, 75)


def solve(side, depth, last, all_cells=False):
    require(3 <= depth <= 5 and 830 <= last <= 1024, "outside supported shear stage")
    g, clock, E, free, shape, w, control, M, boundary, _sources = problem(side, depth)
    B = E[:, free]
    K = g.k + E.T @ np.kron(M, np.diag([KT, KT, KN])) @ E
    inv = np.linalg.solve(K[np.ix_(free, free)], np.eye(600))
    transfer = KT * inv @ B.T
    H = B @ transfer
    flags = np.full(len(control), all_cells)
    slip = np.zeros((len(w), 2))
    prev = old = None
    results = []
    stats = []
    for j in range(829, last + 1):
        require(clock[j - 1, 0] == 1, "unexpected phase")
        u = boundary[j - 1].copy()
        u[free] = inv @ (g.load - g.initial - K @ u)[free]
        initial = E @ u
        y = initial if prev is None else prev + initial - old
        count = 0
        for it in range(16):
            if all_cells:
                mask = slice(None)
                count += len(w)
            else:
                flags = active(control, y, flags)
                mask = np.repeat(flags, 36)
                count += int(mask.sum())
            new, f, D = correction(shape[mask], w[mask], y, slip[mask])
            res = y - initial - H @ f
            if np.max(abs(res)) < 5e-18:
                break
            y = y - np.linalg.solve(np.eye(75) - H @ D, res)
        else:
            raise ValueError(("failed Newton correction", j))
        u[free] += transfer @ f
        slip[mask] = new
        prev, old = E @ u, initial
        results.append(u)
        visits = len(w) if all_cells else int(mask.sum())
        stats.append([j, it + 1, visits, count])
        print(side, j, it + 1, visits, count, flush=True)
    return np.array(results), np.array(stats)


def inspect(data, side, depth):
    g, clock, E, free, h, w, _control, _M, fixed, _ = problem(side, depth)
    n = len(data)
    require(data.shape == (n, 750) and np.isfinite(data).all(), "bad field")
    np.testing.assert_array_equal(data[:, ~free], fixed[828 : 828 + n, ~free])
    scale = np.linalg.norm(g.load)
    old = None
    ratios = []
    for k, u in enumerate(data):
        point = h @ (E @ u).reshape(25, 3)
        require(point[:, 2].max() < 0, "opened face")
        if old is None:
            require(
                np.all(np.linalg.norm(point[:, :2], axis=1) < -RATIO * point[:, 2]),
                "initial slip",
            )
            q = point * np.array([KT, KT, KN])
        else:
            require(
                np.max(np.linalg.norm(point - old, axis=1)) <= clock[828 + k, 2],
                "multiple substeps",
            )
            q, _, _ = material(old, point, q[:, :2], np.ones(len(w), int))
        f = h.T @ (w[:, None] * q)
        r = g.k @ u + g.initial - g.load + E.T @ f.ravel()
        ratios.append(float(np.linalg.norm(r[free]) / scale))
        old = point
    require(max(ratios) < 1e-10, "discrete residual")
    return ratios


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("side", choices=("minus", "plus"))
    cli.add_argument("dest", type=Path)
    cli.add_argument("--depth", type=int, default=4)
    cli.add_argument("--last", type=int, default=876)
    cli.add_argument("--all-cells", action="store_true")
    args = cli.parse_args()
    u, stats = solve(args.side, args.depth, args.last, args.all_cells)
    ratios = inspect(u, args.side, args.depth)
    print(
        "verified",
        args.side,
        max(ratios),
        int(stats[:, 3].sum()),
        int(stats[:, 1].sum() * 72 * 4**args.depth),
    )
    with args.dest.open("xb") as fp:
        np.savez_compressed(
            fp, u=u, stats=stats, residual=ratios, side=args.side, depth=args.depth
        )
