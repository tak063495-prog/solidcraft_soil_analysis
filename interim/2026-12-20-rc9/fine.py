"""Solve the entire cycle with 73,728 points using an auxiliary coarse tangent.

The coarse rule supplies an iteration matrix only. Residuals and the
committed tractions always use the fine grid, including all internal steps.
"""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc8"))
import cycle as cy


def force(h, w, y, start, elastic, width, ix, M, *, use_mass=False):
    end = h @ y.reshape(25, 3)
    delta = end - start
    many = (delta[:, 0] ** 2 + delta[:, 1] ** 2 + delta[:, 2] ** 2) > width**2
    p = end[:, 2]
    crossing = (start[:, 2] > 0) & (p < 0)
    v = elastic + delta[:, :2]
    v[crossing] = (
        elastic[crossing]
        + (p[crossing] / delta[crossing, 2])[:, None] * delta[crossing, :2]
    )
    length = np.sqrt(v[:, 0] ** 2 + v[:, 1] ** 2)
    ratio = np.maximum(-cy.RATIO * p, 0.0) / np.maximum(length, 1e-200)
    v *= np.minimum(1.0, ratio)[:, None]
    if many.any():
        n = cy.count_steps(start[many], end[many], width)
        v[many] = cy.tangential(start[many], end[many], elastic[many], n)[0]
    f = np.empty((25, 3))
    if use_mass and np.count_nonzero(p >= 0) > len(w) // 2:
        # Avoid summing thousands of large open-point displacements.
        # h.T W h = M exactly for this positive degree-eight rule.
        f[:, :2] = M @ y.reshape(25, 3)[:, :2] - h.T @ (w[:, None] * v)
    else:
        f[:, :2] = h.T @ (w[:, None] * (end[:, :2] - v))
    f[:, 2] = M @ y[2::3] - cy.normal(y[2::3], ix)
    return f.ravel()


def solve(side, dest, *, opening=False, state=None):
    aux = cy.problem(side, 3)
    depth = 6 if opening else 5
    if state is None:
        state = cy.problem(side, depth)
    else:
        cy.require(not opening and len(state[5]) == 10640, "unknown rule")
        depth = "split8"
    g, clock, E, free, h, w, _, M, boundary, _ = state
    ix = cy.faces(g, side)
    K = g.k + E.T @ np.kron(M, np.diag(cy.D)) @ E
    inv = np.linalg.solve(K[np.ix_(free, free)], np.eye(free.sum()))
    B = E[:, free]
    transfer = inv @ B.T * np.tile(cy.D, 25)
    H = B @ transfer
    prev = np.zeros((len(w), 3))
    tau = np.zeros((len(w), 2))
    a = np.zeros((len(aux[5]), 3))
    b = np.zeros((len(aux[5]), 2))
    history = []
    report = []
    yold = np.zeros(75)
    old = np.zeros(75)
    first, last = (829, 1051) if opening else (1, len(clock))
    # The first possible sliding update is 830. At 829 the zero
    # slip, sticking solution is independent of the previous elastic
    # displacements. Replay from the saved 828 state in check_fine.
    for j, row in enumerate(clock[first - 1 : last], first):
        u = boundary[j - 1].copy()
        u[free] = inv @ (cy.external(g, row) - g.initial - K @ u)[free]
        initial = E @ u
        y = yold + (initial - old)
        elastic = tau / cy.KT
        for it in range(20):
            f = force(h, w, y, prev, elastic, row[2], ix, M, use_mass=depth == "split8")
            residual = y - initial - H @ f
            if np.max(abs(residual)) <= 1.5e-17:
                break
            if it < 6:
                tangent = cy.linearize(aux[4], aux[5], y, a, b / cy.KT, row[2])[1]
            else:
                tangent = cy.linearize(h, w, y, prev, elastic, row[2])[1]
            y -= np.linalg.solve(np.eye(75) - H @ tangent, residual)
        else:
            raise ValueError(("failed", j, max(abs(residual))))
        u[free] += transfer @ f
        gap, prev, tau, counts, parts, slip = cy.replay(state, u, prev, tau, row, ix)
        cy.require(gap < 1e-10, "unbalanced")
        if opening and j == 829:
            cy.require(
                counts[1] == len(w)
                and max(abs(tau / cy.KT - prev[:, :2]).flat) < 1e-17,
                "expected sticking",
            )
        _, a, b, *_ = cy.replay(aux, u, a, b, row)
        yold, old = E @ u, initial
        history.append(u)
        report.append([j, row[0], it + 1, gap, *counts, parts, *slip])
        if j % (10 if opening else 100) == 0 or row[1] == 1:
            print("ok", j, gap, it + 1, counts, parts, flush=True)
    with dest.open("xb") as fp:
        np.savez_compressed(
            fp,
            u=np.array(history),
            report=np.array(report),
            side=side,
            depth=depth,
            mixed=True,
        )


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser()
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("dest", type=Path)
    cli.add_argument("--opening", action="store_true")
    solve(**vars(cli.parse_args()))
