"""C-02 on a finer common integration grid, with a separate full residual check."""

import argparse
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CT = HERE.parent / "2026-12-12-contact-trace"
sys.path.insert(0, str(CT))
import chain_balance as c
from face_balance import WINDOWS
from normal_load import MASS, ROOT
from pressure_balance import Seam, exact, material, partitions, trace, yield_ratio
from pressure_tangent import condense
from traction_rule import grid_rule, quadrature, shape_at


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def rule(depth, order, rotate=0):
    require(
        2 <= depth <= 8 and 5 <= order <= 9 and rotate in (0, 1, 2), "unsupported rule"
    )
    t = np.eye(3)[None]
    for _ in range(depth):
        a, b, d = t.transpose(1, 0, 2)
        e, f, h = (a + b) / 2, (b + d) / 2, (d + a) / 2
        t = np.concatenate(
            [np.stack(v, axis=1) for v in ((a, e, h), (e, b, f), (h, f, d), (e, f, h))]
        )
    w, p, _ = quadrature(order)
    n = order**2 * len(t)
    r = np.zeros(((n + 255) // 256 * 256, 16))
    for i in range(0, len(t), 1024):
        points = (np.roll(p, rotate, axis=1) @ t[i : i + 1024]).reshape(-1, 3)
        start = i * order**2
        r[start : start + len(points), :15] = shape_at(points)
    r[:n, 15] = np.tile(w * 0.5 / len(t), len(t))
    np.testing.assert_allclose(
        r[:, :15].T @ (r[:, 15:] * r[:, :15]), 0.5 * ROOT.T @ MASS, atol=6e-14, rtol=0
    )
    return r.reshape(-1, 256, 16).transpose(0, 2, 1).copy()


class Kernel:
    def __init__(self, exe, ix, grid):
        self.ix = ix
        self.child = subprocess.Popen(
            [exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE
        )
        self.child.stdin.write(np.array([len(grid)], "<f8").tobytes())
        self.child.stdin.write(memoryview(grid).cast("B"))
        self.child.stdin.flush()

    def close(self):
        self.child.stdin.close()
        self.child.stdout.close()
        require(self.child.wait() == 0, "contact kernel failed")

    def evaluate(self, x, mode=1):
        require(
            x.shape == (25, 3) and np.isfinite(x).all() and mode in (1, 2, 3),
            "bad trial",
        )
        self.child.stdin.write(bytes([mode]) + x[self.ix].astype("<f8").tobytes())
        self.child.stdin.flush()
        data = np.frombuffer(self.child.stdout.read(61 * 8), dtype="<f8")
        require(len(data) == 61 and np.isfinite(data).all(), "bad contact output")
        q = np.zeros((25, 3))
        np.add.at(q[:, :2], self.ix, data[:-1].reshape(2, 15, 2))
        return q

    def commit(self):
        self.child.stdin.write(bytes([0]))


def source(base, side):
    g = c.geometry()
    clock, _, u, ids, other, ix, *_ = c.sources(g, side)
    meta = c.load(CT / "duffy-6/comparison.json")["sides"][side]
    key, path, _ = c.records(base, side, 6, meta, ix, u, np.isnan(g.constraint))
    c.check_layout(g, ids, other, ix)
    return g, clock, ids, other, ix, key, path


def run(root, exe, side, depth, order, rotate, out):
    start = time.monotonic()
    g, clock, ids, other, ix, key, path = source(root, side)
    guesses = trace(path, ids, other)
    free, K, lift, jump, base, origins, scale, load = condense(
        g, clock, path, ids, other
    )
    grid = rule(depth, order, rotate)
    seam = Seam(*grid_rule(3, ix), ix, 9)
    kernel = Kernel(exe, ix, grid)
    coarse = np.zeros((4156, 750))
    metrics = []
    forces = []

    def save():
        np.savez(
            out,
            source=key,
            side=side,
            depth=depth,
            order=order,
            rotate=rotate,
            u=coarse[: len(metrics)],
            checks=np.array(metrics),
            contact=np.array(forces),
        )

    print("prepared", side, depth, order, flush=True)
    try:
        for i, guess in enumerate(guesses):
            j = i + 1
            skip = next((name for name, (a, b) in WINDOWS.items() if a <= j <= b), None)
            z = guess.copy()
            if skip:
                # The audited stick and fully open windows have analytic tractions.
                # At their last increment restore the complete integration state.
                field = path[i]
                q = (
                    seam.mass @ z * np.array([2e5, 2e5, 1e6])
                    if skip == "stick"
                    else np.zeros((25, 3))
                )
                n = 0
                if j == WINDOWS[skip][1]:
                    mode = 2 if skip == "stick" else 3
                    np.testing.assert_allclose(
                        kernel.evaluate(z, mode)[:, :2], q[:, :2], rtol=0, atol=1e-11
                    )
                    kernel.commit()
                    seam.old = seam.shape @ z
                    seam.tau = (
                        seam.old[:, :2] * 2e5 if mode == 2 else np.zeros_like(seam.tau)
                    )
                first = 0.0
            else:
                for n in range(20):
                    q = kernel.evaluate(z)
                    q[:, 2], _ = exact(z[:, 2], ix, 10)
                    residual = K @ (z.ravel() - origins[i]) + q.ravel()
                    size = np.sqrt(2) * np.linalg.norm(residual) / scale[i]
                    if n == 0:
                        first = size
                    target = seam.shape @ z
                    counts = partitions(seam.old, target)
                    if size < 1.5e-11:
                        break
                    jac = seam.jacobian(K, z, target, counts)
                    z -= np.linalg.solve(jac, residual).reshape(25, 3)
                else:
                    raise ArithmeticError(f"step {j} unbalanced residual {size}")
                field = path[i].copy()
                field[free] = base[i] + lift @ (z.ravel() - origins[i])
                require(
                    np.max(abs(jump @ field[free] - z.ravel())) < 1e-15, "wrong trace"
                )
                seam.tau = material(seam.old, target, seam.tau, counts)[0][:, :2]
                seam.old = target
                kernel.commit()
            r = (g.k @ field + g.initial - load[i])[free] + jump.T @ q.ravel()
            gap = np.linalg.norm(r) / scale[i]
            ratio = yield_ratio(g, field)
            require(
                np.isfinite(gap) and gap < 1.0e-10 and ratio <= 1e-8,
                f"step {j} gap {gap} yield {ratio}",
            )
            metrics.append([gap, n, first, ratio, np.max(abs(field - path[i]))])
            coarse[i] = field
            forces.append(q)
            if j % 64 == 0 or j in (829, 857, 1049, 2002, 3613, 3705, 4156):
                print(
                    j,
                    np.max(np.array(metrics)[:, 0]),
                    n,
                    round(time.monotonic() - start, 2),
                    flush=True,
                )
                if j % 512 == 0 or j in (857, 1049):
                    save()
    finally:
        kernel.close()
        save()


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("exe", type=Path)
    p.add_argument("side", choices=("plus", "minus"))
    p.add_argument("out", type=Path)
    p.add_argument("--depth", type=int, default=7)
    p.add_argument("--order", type=int, default=6)
    p.add_argument("--rotate", type=int, default=0)
    a = p.parse_args()
    if a.out.exists():
        p.error("choose a fresh destination")
    run(a.root, a.exe, a.side, a.depth, a.order, a.rotate, a.out)
