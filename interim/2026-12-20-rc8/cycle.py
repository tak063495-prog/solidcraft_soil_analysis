"""Condensed full-cycle C-02 solver including opening, closure and internal steps.

Only prescribed displacement, external force and the last committed contact
state enter Newton. Re-evaluate every equilibrium with the original material
routine at the reconstructed displacements, independently of the predictor.
"""

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc7"))
from active_contact import KN, KT, RATIO, material, problem, require, sp
from normal_load import ROOT, assemble, integrate_load


def normal(y, ix):
    local, _ = integrate_load(-(y[ix] @ ROOT.T), 7)
    return -assemble(local, ix)


def faces(g, side):
    return np.asarray(sp.chain.sources(g, side)[5])


D = np.array([KT, KT, KN])


def count_steps(before, end, width):
    require(width > 0 and np.isfinite(width), "invalid increment width")
    return np.maximum(1, np.ceil(np.linalg.norm(end - before, axis=1) / width)).astype(
        int
    )


def tangential(start, end, elastic, counts):
    """Differentiate each projected elastic displacement inside a fixed count region."""
    n = len(end)
    delta = (end - start) / counts[:, None]
    z = start[:, 2]
    tau = elastic.copy()
    derivative = np.zeros((n, 2, 3))
    for part in range(counts.max()):
        indices = np.flatnonzero(counts > part)
        h = 1.0 / counts[indices]
        a = z[indices] + part * delta[indices, 2]
        b = np.where(
            counts[indices] == part + 1, end[indices, 2], a + delta[indices, 2]
        )
        opening = b >= 0
        cut = (a > 0) & ~opening
        fraction = np.ones(len(a))
        slope = np.zeros(len(a))
        length = a[cut] - b[cut]
        fraction[cut] = -b[cut] / length
        slope[cut] = -z[indices[cut]] * h[cut] / length**2
        trial = tau[indices] + fraction[:, None] * delta[indices, :2]
        tangent = derivative[indices]
        tangent[:, 0, 0] += fraction * h
        tangent[:, 1, 1] += fraction * h
        tangent[:, :, 2] += slope[:, None] * delta[indices, :2]
        radial = np.hypot(trial[:, 0], trial[:, 1])
        limit = -RATIO * b
        slide = (radial > limit) & ~opening
        if slide.any():
            u = trial[slide] / radial[slide, None]
            trial[slide] = limit[slide, None] * u
            A = tangent[slide]
            projected = A - u[:, :, None] * (u[:, None, :] @ A)
            A = (limit[slide] / radial[slide])[:, None, None] * projected
            A[:, :, 2] -= u * (RATIO * (part + 1) * h[slide])[:, None]
            tangent[slide] = A
        trial[opening] = 0.0
        tangent[opening] = 0.0
        tau[indices] = trial
        derivative[indices] = tangent
    return tau, derivative


def linearize(shape, w, jump, start, elastic, width):
    end = shape @ jump.reshape(25, 3)
    counts = count_steps(start, end, width)
    opened = end[:, 2] >= 0
    crossing = (start[:, 2] > 0) & ~opened
    tau = elastic + end[:, :2] - start[:, :2]
    slip = np.hypot(tau[:, 0], tau[:, 1]) > -RATIO * end[:, 2]
    mask = opened | crossing | slip | (counts > 1)
    jac = np.zeros((25, 3, 25, 3))
    if mask.any():
        u, g = tangential(start[mask], end[mask], elastic[mask], counts[mask])
        tau[mask] = u
        g[:, :2, :2] -= np.eye(2)
        h = shape[mask]
        d = -w[mask, None, None] * g
        for i in range(2):
            for j in range(3):
                jac[:, i, :, j] = h.T @ (d[:, i, j, None] * h)
        if opened.any():
            s = shape[opened]
            jac[:, 2, :, 2] = s.T @ (w[opened, None] * s)
    correction = end.copy()
    correction[:, :2] -= tau
    correction[:, 2] = np.maximum(end[:, 2], 0.0)
    load = shape.T @ (w[:, None] * correction)
    return load.ravel(), jac.reshape(75, 75)


def external(g, row):
    phase, time, _width = row
    return (1 - time) * g.initial + time * g.load if phase == 0 else g.load


def replay(state, u, previous, tau, row, ix=None):
    g, _clock, E, free, h, w, *_ = state
    end = h @ (E @ u).reshape(25, 3)
    counts = count_steps(previous, end, row[2])
    force, slip, status = material(previous, end, tau, counts)
    contact = h.T @ (w[:, None] * force)
    if ix is not None:
        contact[:, 2] = KN * normal((E @ u)[2::3], ix)
    load = external(g, row)
    error = (g.k @ u + g.initial - load + E.T @ contact.ravel())[free]
    ratio = float(np.linalg.norm(error) / max(np.linalg.norm(load), 1.0))
    return (
        ratio,
        end,
        force[:, :2],
        np.bincount(status, minlength=3),
        int(counts.sum()),
        w @ slip,
    )


def solve(side, depth, last, dest, mixed=False):
    state = problem(side, depth)
    g, clock, E, free, h, w, _, M, boundary, _ = state
    ix = faces(g, side) if mixed else None
    require(1 <= last <= len(clock), "invalid endpoint")
    K = g.k + E.T @ np.kron(M, np.diag(D)) @ E
    inv = np.linalg.solve(K[np.ix_(free, free)], np.eye(free.sum()))
    B = E[:, free]
    transfer = inv @ B.T * np.tile(D, 25)
    H = B @ transfer
    prev = np.zeros((len(w), 3))
    tau = np.zeros((len(w), 2))
    history = []
    report = []
    yold = np.zeros(75)
    old = np.zeros(75)
    for j, row in enumerate(clock[:last], 1):
        u = boundary[j - 1].copy()
        u[free] = inv @ (external(g, row) - g.initial - K @ u)[free]
        initial = E @ u
        y = yold + (initial - old)
        elastic = tau / KT
        for it in range(20):
            f, tangent = linearize(h, w, y, prev, elastic, row[2])
            if mixed:
                # Use the d4 derivative as a quasi-Newton predictor only.
                f[2::3] = M @ y[2::3] - normal(y[2::3], ix)
            residual = y - initial - H @ f
            if np.max(abs(residual)) <= 1.5e-17:
                break
            y -= np.linalg.solve(np.eye(75) - H @ tangent, residual)
        else:
            print("failed", j, max(abs(residual)), flush=True)
            break
        u[free] += transfer @ f
        gap, point, q, counts, parts, slip = replay(state, u, prev, tau, row, ix)
        if not gap < 1e-10:
            print("rejected", j, gap, flush=True)
            break
        yold, old = E @ u, initial
        prev, tau = point, q
        history.append(u)
        report.append([j, row[0], it + 1, gap, *counts, parts, *slip])
        if j % 100 == 0 or row[1] == 1 or j == last:
            print("ok", j, gap, it + 1, counts, parts, flush=True)
    with dest.open("xb") as fp:
        np.savez_compressed(
            fp,
            u=np.array(history),
            report=np.array(report),
            side=side,
            depth=depth,
            mixed=mixed,
        )
    require(len(history) == last, "incomplete cycle")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("depth", type=int, choices=(3, 4, 5))
    cli.add_argument("dest", type=Path)
    cli.add_argument("--last", type=int, default=4156)
    cli.add_argument(
        "--mixed",
        action="store_true",
        help="integrate the compressed region to depth 7",
    )
    solve(**vars(cli.parse_args()))
