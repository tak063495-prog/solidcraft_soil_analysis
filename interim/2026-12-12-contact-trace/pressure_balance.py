"""Balance clipped normal loads with path-dependent shear on P8 or Duffy points."""

import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
from normal_correct import TOL, exact
from normal_load import ROOT
from pressure_tangent import condense, local_derivative, tangent
from shear_replay import HASHES, WIDTH, digest, fine, geometry, material, trace
from traction_rule import grid_rule

LIMIT = 60
BLOCK = 128
LABELS = (
    "ratio",
    "max_linear",
    "yield",
    "iterations",
    "partitions",
    "radius_kn",
    "bound_ratio",
    "endpoint_work_min",
    "backtracks",
)


def partitions(old, new):
    return np.maximum(1, np.ceil(np.linalg.norm(new - old, axis=1) / WIDTH)).astype(int)


def yield_ratio(g, u):
    from refined import ref

    return max(
        float(np.max(ref.normalized_yield(mc, s0 - (b @ u[dofs]) @ d.T)))
        for b, dofs, d, s0, mc in g.operators
    )


class Seam:
    def __init__(self, shape, w, ix, depth=8):
        if depth not in (8, 9):
            raise ValueError("unsupported pressure depth")
        self.depth = depth
        self.ix = ix
        self.shape = shape
        self.area = w
        self.weighted = np.ascontiguousarray(shape.T * w)
        self.coarse, self.cw = grid_rule(3, ix)
        self.mass = self.coarse.T @ (self.cw[:, None] * self.coarse)
        self.old = np.zeros((len(shape), 3))
        self.tau = np.zeros((len(shape), 2))
        self.slip = np.zeros_like(self.tau)

    def force(self, x, n):
        target = self.shape @ x
        q, ds, status = material(self.old, target, self.tau, n)
        nodal = self.weighted @ q
        nodal[:, 2], radius = exact(x[:, 2], self.ix, self.depth)
        return nodal, target, q, ds, status, radius

    def jacobian(self, stiff, x, target, n):
        gap = x[:, 2]
        coeff = gap[self.ix] @ ROOT.T
        if np.max(coeff) < 0:
            pressure = self.mass
        elif np.min(coeff) > 0:
            pressure = np.zeros_like(self.mass)
        else:
            closed = self.coarse @ gap <= 0
            pressure = self.coarse.T @ ((self.cw * closed)[:, None] * self.coarse)
        local = local_derivative(self.old, target, self.tau, n)
        return tangent(stiff, self.shape, self.area, local, pressure)

    def advance(self, stiff, origin, scale, guess):
        x = guess.copy()
        counts = partitions(self.old, self.shape @ x)
        max_linear = 0.0
        cuts = 0

        def evaluate(current, n):
            result = self.force(current, n)
            r = stiff @ (current.ravel() - origin) + result[0].ravel()
            return result, r, float(np.linalg.norm(r))

        result, r, size = evaluate(x, counts)
        for iteration in range(LIMIT):
            target = result[1]
            if np.sqrt(2) * size < 0.75 * TOL * scale:
                needed = partitions(self.old, target)
                if np.array_equal(needed, counts):
                    return x, counts, result, max_linear, iteration, cuts
                counts = needed
                result, r, size = evaluate(x, counts)
                continue
            jac = self.jacobian(stiff, x, target, counts)
            dx = np.linalg.solve(jac, -r)
            error = np.linalg.norm(jac @ dx + r) / size
            if not error <= TOL:
                raise ArithmeticError(f"linear residual {error}")
            max_linear = max(error, max_linear)
            for power in range(16):
                candidate = x + dx.reshape(-1, 3) / (2**power)
                where, new, amount = evaluate(candidate, counts)
                if amount < size:
                    x, result, r, size = candidate, where, new, amount
                    cuts += power
                    break
            else:
                raise ArithmeticError(f"line search {size}")
        raise ArithmeticError(f"Newton limit {size}")


def save(root, rows, accepted, seam):
    first = accepted - len(rows) + 1
    target = root / f"block-{first:04}-{accepted:04}.npz"
    u, steps, signed = map(np.stack, zip(*rows, strict=True))
    with target.open("xb") as stream:
        np.savez(
            stream,
            u=u,
            steps=steps,
            signed=signed,
            old=seam.old,
            tau=seam.tau,
            slip=seam.slip,
        )
    return {
        "first": first,
        "last": accepted,
        "file": target.name,
        "sha256": digest(target),
    }


def shear_rule(indices, shape, weights, shear_depth):
    if shear_depth is None:
        return shape, weights, None
    if type(shear_depth) is not int or shear_depth not in (3, 4, 5, 6):
        raise ValueError("unsupported tangential quadrature")
    shape, weights = grid_rule(shear_depth, indices)
    data = np.column_stack([weights, shape]).astype("<f8", copy=False)
    return (
        shape,
        weights,
        {
            "type": "duffy6",
            "depth": shear_depth,
            "points": len(weights),
            "sha256": hashlib.sha256(data.tobytes()).hexdigest(),
        },
    )


def solve(g, side, folders, output, depth=8, *, shear_depth=None):
    root = output / side
    root.mkdir(parents=True, exist_ok=False)
    clock, prior, ids, other, ix, shape, w, _, source = fine(g, side, folders)
    shape, w, rule = shear_rule(ix, shape, w, shear_depth)
    guesses = trace(prior, ids, other)
    free, stiff, lift, jump, base, origins, scale, loads = condense(
        g, clock, prior, ids, other
    )
    seam = Seam(shape, w, ix, depth)
    rows = []
    blocks = []
    accepted = 0
    state = "running"
    start = time.monotonic()
    try:
        for i, guess in enumerate(guesses):
            if (output / "stop").exists():
                state = "stopped"
                break
            x, counts, result, linear, it, cuts = seam.advance(
                stiff, origins[i], scale[i], guess
            )
            nodal, target, q, ds, _, radius = result
            u = prior[i].copy()
            u[free] = base[i] + lift @ (x.ravel() - origins[i])
            if np.max(abs(jump @ u[free] - x.ravel())) > 1e-15:
                raise ArithmeticError("inconsistent recovered jump")
            full = (g.k @ u + g.initial - loads[i])[free] + jump.T @ nodal.ravel()
            ratio = float(np.linalg.norm(full) / scale[i])
            y = yield_ratio(g, u)
            work = float(np.min(np.sum(q[:, :2] * ds, axis=1)))
            metrics = np.array(
                [
                    ratio,
                    linear,
                    y,
                    it,
                    counts.sum(),
                    radius,
                    ratio + np.sqrt(2) * radius / scale[i],
                    work,
                    cuts,
                ]
            )
            if not (
                ratio < TOL
                and y <= 1e-8
                and work >= -1e-14
                and np.isfinite(metrics).all()
            ):
                raise ArithmeticError(f"full replay {metrics}")
            seam.old = target
            seam.tau = q[:, :2]
            seam.slip += ds
            rows.append((u, metrics, w @ seam.slip))
            accepted += 1
            if len(rows) == BLOCK:
                blocks.append(save(root, rows, accepted, seam))
                rows = []
                print(
                    side,
                    accepted,
                    ratio,
                    it,
                    round(time.monotonic() - start, 2),
                    flush=True,
                )
        else:
            state = "complete"
    except Exception as exc:
        state = f"failed at {accepted + 1}: {exc}"
        raise
    finally:
        if rows:
            blocks.append(save(root, rows, accepted, seam))
        with (root / "record.json").open("x", encoding="utf8") as file:
            json.dump(
                {
                    "side": side,
                    "source": source["files"],
                    **({"depth": depth} if depth != 8 else {}),
                    **({"shear_quadrature": rule} if rule is not None else {}),
                    "accepted": accepted,
                    "state": state,
                    "columns": LABELS,
                    "blocks": blocks,
                },
                file,
                indent=2,
            )
    print(side, state, accepted, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("first", "second", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("side", choices=HASHES)
    cli.add_argument("--depth", type=int, choices=(8, 9), default=8)
    cli.add_argument("--shear-depth", type=int, choices=(3, 4, 5, 6))
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    solve(
        geometry(),
        args.side,
        (args.first, args.second),
        args.output,
        args.depth,
        shear_depth=args.shear_depth,
    )
