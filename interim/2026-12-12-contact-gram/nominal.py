"""Enclose the spatially varying nominal projection with Bernstein coefficients."""

import argparse
import json
import math
from pathlib import Path
import tempfile
import numpy as np

from contact_gram import R, chain, grams, load, loc


def mass():
    # Degree-four Bernstein products integrate exactly on the reference patch.
    alpha = chain.face.base.prev.ALPHA

    def entry(a, b):
        return (
            math.prod(math.comb(int(i + j), int(i)) for i, j in zip(a, b, strict=True))
            / 3150
        )

    m = np.array([[entry(a, b) for b in alpha] for a in alpha])
    np.testing.assert_allclose(m.sum(1), 1 / 15, rtol=1e-14)
    return m


def project_coeff(t, r, *, hinge=False):
    """P_r(t) - t evaluated on each control point, with interpolation error."""
    norm = np.linalg.norm(t, axis=2)
    excess = norm - r
    values = -t * (np.maximum(excess, 0) / np.maximum(norm, 1e-90))[:, :, None]
    dt = 0.5 * np.linalg.norm(np.ptp(t, axis=1), axis=1)
    dr = 0.5 * np.ptp(r, axis=1)
    # The mean distance to a weighted mean is bounded by the RMS deviation.
    # Each coordinate variance is at most one quarter its range squared.
    err = dt + dr
    # Stick is convex in (t,r). Covers all interior Bernstein combinations.
    stick = excess.max(1) < -1e-10
    lo, hi = t.min(1), t.max(1)
    lower = np.linalg.norm(np.maximum(0.0, np.maximum(lo, -hi)), axis=1)
    sliding = lower > r.max(1) + 1e-10
    s = np.maximum(lower, 1e-90)
    # For unit directions n_i and the direction n of the mean trial, the
    # tangential deviation uses E[(t_i-t)*(1/s_i-1/s)] and the normal
    # deviation uses E[|n_i-n|²]/2. Their sum costs <= 1.5 Var(t)/lower².
    curved = 1.5 * r.max(1) * (dt / s) ** 2 + dr * dt / s
    err = np.where(stick, 0.0, np.where(sliding, np.minimum(err, curved), err))
    mixed = ~(stick | sliding)
    if hinge:
        # For mixed cells bound the scalar positive-part interpolation gap
        # first, retaining correlation between trial length and capacity.
        # E positive(y) - positive(E y) <= a*b/(a+b) on [-a,b].
        idx = mixed & (lower > 1e-12)
        if idx.any():
            pos = np.maximum(excess[idx].max(1), 0.0)
            neg = np.maximum(-excess[idx].min(1), 0.0)
            gap = pos * neg / np.maximum(pos + neg, 1e-90)
            # E|t| - |Et| <= Var(t)/(2*lower); the unit-direction
            # deviation is at most |t-Et|/lower. Both use the same box.
            curvature = dt[idx] ** 2 / (2 * lower[idx])
            rotation = pos * dt[idx] / lower[idx]
            err[idx] = np.minimum(
                err[idx], (gap + curvature + rotation) * (1 + 1e-10) + 1e-11
            )
    return values, err, mixed


def integrate(ctx, depth, *, hinge=False):
    n = len(ctx.u)
    zeros = np.zeros((len(ctx.selected), 2))
    forces = []
    guards = []
    for u, (phase, t, _) in zip(ctx.u, ctx.clock, strict=True):
        f, _, _, _, guard, _, _ = chain.assemble(
            ctx.red,
            u,
            phase,
            t,
            (zeros, zeros),
            (zeros, zeros),
            ctx.kn,
            ctx.kt,
            ctx.p13["guard_kn"],
        )
        guards.append(guard)
        forces.append(f)
    error = np.zeros(n)
    mats, M = loc.subdivision(), mass()
    counts = [0] * (depth + 1)
    for block, geo in zip(ctx.red.blocks, ctx.mesh, strict=True):
        _, _, ids, *_ = block
        _, raw, _, sign, areas, gain2 = geo
        jumps = [
            (u.reshape(-1, 3)[ids[1]] - u.reshape(-1, 3)[ids[0]]) * [1, 1, sign]
            for u in ctx.u
        ]
        V = [
            (ctx.A[:, ctx.ix[3 * ids[1] + d]] - ctx.A[:, ctx.ix[3 * ids[0] + d]]).T
            for d in (0, 1)
        ]
        W = raw.reshape(-1, 15, 15)
        vv = sum(v @ v.T for v in V)
        amps = np.sqrt(((W @ vv) * W).sum(2).max(1)) + 1e-10 * np.linalg.norm(
            ctx.A
        ) * np.sqrt(gain2)
        totals = np.zeros((n, 15, 2))

        def batch(cells, weights, amp, level):
            h = np.zeros((len(cells), 15, 2))
            err = np.zeros(len(cells))
            split = np.zeros(len(cells), bool)
            approximations = []
            for jump, u in zip(jumps, ctx.u, strict=True):
                coeff = cells @ jump
                assert np.max(coeff[:, :, 2]) < -1e-11 * np.max(abs(u))
                t = ctx.kt * coeff[:, :, :2] + h
                r = -ctx.kn * ctx.mu * coeff[:, :, 2]
                delta, bound, mixed = project_coeff(t, r, hinge=hinge)
                h = h + delta
                err = err + bound
                split |= mixed
                approximations.append((h, err))
            if level < depth:
                split |= err > 2e-5
            else:
                split[:] = False
            keep = ~split
            counts[level] += int(keep.sum())
            w = weights[keep]
            # The projection is nonexpansive in its previous history.
            for j, (h, e) in enumerate(approximations):
                totals[j] += (
                    (cells[keep].transpose(0, 2, 1) @ M @ h[keep]) * w[:, None, None]
                ).sum(0)
                error[j] += (w * amp[keep]) @ (e[keep] * (1 + 1e-9) + (j + 1) * 1e-10)
            selected = np.flatnonzero(split)
            for i in range(0, len(selected), 128):
                k = selected[i : i + 128]
                child = (mats[None] @ cells[k, None]).reshape(-1, 15, 15)
                batch(
                    child, np.repeat(weights[k] / 4, 4), np.repeat(amp[k], 4), level + 1
                )

        for i in range(0, len(W), 512):
            batch(W[i : i + 512], areas[i : i + 512], amps[i : i + 512], 0)
        for f, integrals in zip(forces, totals, strict=True):
            for nodes, side in zip(ids, (-1, 1), strict=True):
                f[nodes, :2] += side * integrals
    actions = [ctx.A @ f.ravel()[ctx.red.free] for f in forces]
    margins = [
        np.linalg.norm(ctx.A)
        * (guard + 1e-12 * np.linalg.norm(f.ravel()[ctx.red.free]))
        * (1 + 1e-9)
        for guard, f in zip(guards, forces, strict=True)
    ]
    return actions, error, counts, margins


def inverse_defect(ctx):
    # The reduction belongs to the final refined mesh at every step. Compute
    # the elastic inverse defect afresh on exactly this mesh.
    z = np.zeros_like(ctx.u[0]).reshape(-1, 3)
    with tempfile.TemporaryDirectory() as scratch:
        result = loc.inverse.check(
            ctx.red,
            ctx.mesh,
            np.ones(len(ctx.selected), bool),
            z,
            z,
            0.0,
            ctx.kn,
            ctx.kt,
            ctx.mu,
            R,
            Path(scratch) / "elastic.npz",
        )
    assert result["projected_tangent_defect"] == 0
    return result["elastic_inverse_defect"]


def run(ctx, depth, sweeps=0):
    reference = np.asarray(ctx.u).copy()
    ctx.u = reference.copy()
    coarse = min(depth, 3) if sweeps else depth
    actions, errors, counts, margins = integrate(ctx, coarse)
    old_action = ctx.direct["center_after_inverse_m"]
    idx = 834 - ctx.start
    diff = np.linalg.norm(actions[idx] - old_action)
    assert diff <= errors[idx] + ctx.direct["direct_error_m"] + 1e-12
    # Solve for trial centers only. Each displacement correction is charged
    # against the original 10 nm ball; no trial can enlarge the domain.
    for iteration in range(sweeps):
        for j, a in enumerate(actions):
            ctx.u[j, ctx.red.free] -= a
        actions, errors, counts, margins = integrate(
            ctx, depth if iteration + 1 == sweeps else coarse
        )
    shifts = np.linalg.norm(ctx.u - reference, axis=1) * (1 + 1e-10)
    base = inverse_defect(ctx)
    gain = np.sqrt(np.concatenate([m[-1] for m in ctx.mesh])) * (1 + 1e-12)
    zero = np.zeros((len(gain), 2))
    past = zero, zero
    history = 0.0
    results = []
    prev = ctx.prev
    radius = ctx.p13["previous_radius_m"]
    old = chain.face.expand(loc.box(ctx.mesh, prev), gain * radius)
    consecutive = ctx.start - 1
    for i, (u, action, err) in enumerate(zip(ctx.u, actions, errors, strict=True)):
        step = ctx.start + i
        center = loc.box(ctx.mesh, u)

        def factor(size):
            box = chain.face.expand(center, gain * size)
            state, stick = chain.project(box, past, ctx.kt, ctx.mu * ctx.kn)
            left, right = grams(ctx, ~stick)
            return (
                math.hypot(ctx.kt, ctx.mu * ctx.kn) * left * right * (1 + 1e-9),
                state,
                stick,
                box,
            )

        available = R - shifts[i]
        if available <= 0:
            results.append(dict(step=step, shift_nm=shifts[i] * 1e9, included=False))
            break
        term, _, stick, ball = factor(available)
        delta = loc.box(ctx.mesh, u - prev)
        pad = 1e-13 * (np.max(abs(u)) + np.max(abs(prev))) + 1e-90
        _, count = loc.count_bounds(
            (delta[0] - pad, delta[1] + pad), available + radius, gain, ctx.clock[i][2]
        )
        interior = loc.prior_elastic(
            chain.add_history(old, past, ctx.kt),
            chain.add_history(ball, past, ctx.kt),
            count,
            ctx.kt,
            ctx.kn * ctx.mu,
        )
        eligible = (old[1][:, 2] < 0) & (ball[1][:, 2] < 0) & (stick | interior)
        if not eligible.all():
            results.append(
                dict(step=step, unresolved=int((~eligible).sum()), included=False)
            )
            break
        q = term + base
        guard = max(margins[i], ctx.row["inverse_test"]["force_guard_m"]) * 1.01
        eta = (np.linalg.norm(action) + err + history) * (1 + 1e-9) + guard
        image = shifts[i] + eta + available * q
        radius = float(eta / (1 - q) * (1 + 1e-12)) if q < 1 and image < R else None
        # The previously enclosed prefix is available independently of the
        # new bound. Its radii are used only when they give the tighter ball.
        prior = ctx.radii[i] if i < len(ctx.radii) else None
        if sweeps == 0 and prior is not None:
            radius = min(prior, radius) if radius is not None else prior
        row = dict(
            step=step,
            unresolved=0,
            shift_nm=shifts[i] * 1e9,
            max_substeps=int(count.max()),
            action_nm=np.linalg.norm(action) * 1e9,
            nominal_error_nm=err * 1e9,
            history_nm=history * 1e9,
            guard_nm=guard * 1e9,
            contraction=q,
            image_nm=image * 1e9,
            old_radius_m=prior,
            radius_m=radius,
            included=radius is not None,
            original_center_radius_m=None if radius is None else radius + shifts[i],
        )
        results.append(row)
        if radius is None:
            break
        consecutive = step
        term, past, _, old = factor(radius)
        row["history_increment_m"] = term * radius
        history += term * radius
        prev = u
    return dict(
        sign=ctx.sign,
        depth=depth,
        stop=ctx.start + len(ctx.u) - 1,
        sweeps=sweeps,
        center_depth=coarse,
        counts=counts,
        action_delta_834_nm=diff * 1e9,
        elastic_inverse_defect=base,
        steps=results,
        consecutive=consecutive,
        total=4156,
        threshold=0.001,
        full_history_relative_upper=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("sign", choices=["minus", "plus"])
    parser.add_argument("--depth", type=int, default=2, choices=range(7))
    parser.add_argument("--stop", type=int, default=835, choices=range(834, 841))
    parser.add_argument("--sweeps", type=int, default=0, choices=range(9))
    args = parser.parse_args()
    print(
        json.dumps(
            run(load(args.sign, args.stop), args.depth, args.sweeps),
            indent=2,
            allow_nan=False,
        )
    )
