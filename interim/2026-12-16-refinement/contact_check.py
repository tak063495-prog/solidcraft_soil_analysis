"""Replay every contact force from total displacements outside the condensed solver."""

import hashlib
import sys
from pathlib import Path

import numpy as np
from contact import (
    WINDOWS,
    Kernel,
    exact,
    grid_rule,
    require,
    rule,
    source,
    trace,
    yield_ratio,
)


def replay(root, exe, path, side, depth, order, rotate=0):
    g, clock, ids, other, ix, key, baseline = source(root, side)
    with np.load(path, allow_pickle=False) as f:
        require(
            str(f["side"]) == side
            and str(f["source"]) == key
            and int(f["depth"]) == depth
            and int(f["order"]) == order
            and int(f["rotate"]) == rotate,
            "different rule or history",
        )
        u, forces, checks = f["u"], f["contact"], f["checks"]
        require(
            u.shape == (4156, 750)
            and checks.shape == (4156, 5)
            and forces.shape == (4156, 25, 3)
            and all(np.isfinite(a).all() for a in (u, forces, checks)),
            "invalid saved path",
        )
    free = np.isnan(g.constraint)
    np.testing.assert_array_equal(u[:, ~free], baseline[:, ~free])
    jumps = trace(u, ids, other)
    shape, w = grid_rule(3, ix)
    mass = shape.T @ (w[:, None] * shape)
    kernel = Kernel(exe, ix, rule(depth, order, rotate))
    stats = []
    try:
        for i, z in enumerate(jumps):
            step = i + 1
            block = next((k for k, (a, b) in WINDOWS.items() if a <= step <= b), None)
            if block:
                np.testing.assert_array_equal(u[i], baseline[i])
                q = mass @ z * [2e5, 2e5, 1e6] if block == "stick" else np.zeros_like(z)
                if step == WINDOWS[block][1]:
                    kernel.evaluate(z, 2 if block == "stick" else 3)
                    kernel.commit()
            else:
                q = kernel.evaluate(z)
                kernel.commit()
                q[:, 2], _ = exact(z[:, 2], ix, 10)
            weight = clock[i, 1] if clock[i, 0] == 0 else 1.0
            external = g.initial * (1 - weight) + g.load * weight
            # Assemble both sides explicitly, without the solver's jump or Schur matrices.
            net = (g.k @ u[i] + g.initial - external).reshape(-1, 3)
            net[ids] += q
            net[other] -= q
            residual = np.linalg.norm(net.ravel()[free]) / max(
                1.0, np.linalg.norm(external)
            )
            diff = np.max(abs(q - forces[i]))
            y = yield_ratio(g, u[i])
            require(
                residual < 1e-10 and diff < 1e-10 and y < 1e-8,
                f"step {step} residual {residual} force {diff} yield {y}",
            )
            stats.append([residual, diff, y])
            if step % 512 == 0:
                print(step, residual, diff, flush=True)
    finally:
        kernel.close()
    stats = np.array(stats)
    np.testing.assert_allclose(checks[:, 0], stats[:, 0], rtol=0, atol=2e-12)
    np.testing.assert_allclose(checks[:, 3], stats[:, 2], rtol=0, atol=1e-12)
    np.testing.assert_array_equal(checks[:, 4], np.max(abs(u - baseline), axis=1))
    return stats


if __name__ == "__main__":
    root, exe, path = map(Path, sys.argv[1:4])
    stats = replay(root, exe, path, sys.argv[4], *map(int, sys.argv[5:]))
    np.savez(
        path.with_suffix(".verified.npz"),
        stats=stats,
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
    )
    print(stats.max(axis=0))
