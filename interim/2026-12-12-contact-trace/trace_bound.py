"""Closed-contact enclosure with a separate jump norm on the active faces."""

import argparse
import json
import math
import sys

import numpy as np

from expanded import extend
from contact_gram import R, chain, load, loc, spectral_upper
from nominal import integrate, inverse_defect


def operator_norm(a):
    return math.sqrt(spectral_upper(a.T @ a))


def factors(ctx, active):
    """Bound A D_t*, D, and D A D_t* on one union of material patches.

    Let C have rows sqrt(M) B where B takes the signed nodal jump, and
    M dominates the integral of the outer product of the shape functions.
    Then D*D <= C*C, so D factors through C via a contraction. Restricting
    the rows to the two tangential channels gives the same result for D_t.
    """
    rows, tangents, normals = [], [], []
    for (sl, _, ids, *_), block in zip(ctx.red.blocks, ctx.mesh, strict=True):
        take = active[sl]
        if not take.any():
            continue
        w = block[1].reshape(-1, 15, 15)[take]
        size = block[-2][take] / 15
        gram = w.reshape(-1, 15).T @ (size[:, None, None] * w).reshape(-1, 15)
        # A positive margin covers rounding in the moment sum and factorization.
        gram = (gram + gram.T) * 0.5 + np.eye(15) * (1e-9 * np.trace(gram))
        root = np.linalg.cholesky(gram).T
        for axis in range(3):
            ia, ib = [ctx.ix[3 * nodes + axis] for nodes in ids]
            assert min(ia.min(), ib.min()) >= 0
            assert np.unique(np.r_[ia, ib]).size == 30
            block_row = np.zeros((15, len(ctx.A)))
            block_row[:, ia] = -root
            block_row[:, ib] = root
            rows.append(block_row)
            if axis < 2:
                tangents.append(block_row)
            else:
                normals.append(block_row)
    return rows, tangents, normals


def transfer(ctx, active, *, split=False, blocks=None):
    rows, tangents, normals = factors(ctx, active) if blocks is None else blocks
    if not rows:
        if split:
            return (0.0, 0.0, 0.0), dict(full=0.0, tangential=0.0, normal=0.0)
        return 0.0, 0.0, 0.0
    c, ct = np.vstack(rows), np.vstack(tangents)
    left = ctx.A @ ct.T
    padding = 1e-9 * np.linalg.norm(ctx.A) * np.linalg.norm(ct)
    a = operator_norm(left) + padding
    b = operator_norm(c.T) + 1e-9 * np.linalg.norm(c)
    full = operator_norm(c @ left) + padding * np.linalg.norm(c)
    if not split:
        return a, b, full
    # Use the seminorm (kt ||D_t v|| + km ||D_n v||) / hypot(kt,km)
    # throughout this run. It is bounded by ||D v|| by Cauchy-Schwarz.
    # The two components pass through the same signed tangential input.
    cn = np.vstack(normals)
    t = operator_norm(ct @ left) + padding * np.linalg.norm(ct)
    n = operator_norm(cn @ left) + padding * np.linalg.norm(cn)
    km = ctx.kn * ctx.mu
    separate = (ctx.kt * t + km * n) / math.hypot(ctx.kt, km) * (1 + 1e-12)
    return (a, b, min(full, separate)), dict(full=full, tangential=t, normal=n)


def enclosure(left, right, coupled, lip, residual, base, available, previous):
    # For the error of projection history h, decompose in radial and
    # tangential directions on the slip branch. Tangential changes interpolate
    # between the prior history and -kt*dj_t, radial changes discard prior
    # history. The squared norm is bounded by |dh_old|² + lip² |dj|².
    # Integrate on the union of all possible slip patches to date.
    alpha = residual + base * available
    c, d = lip * right * alpha, lip * coupled
    small_gain = base * left * right * lip + d * (1 - base)
    if not (base < 1 and d < 1 and small_gain < 1):
        return dict(included=False, reason="contraction", loop=d, small_gain=small_gain)
    # x = lip times the jump bound. Pick the upper solution of
    # x >= c + d * hypot(previous,x), with positive roundoff margin.
    den = (1 - d) * (1 + d)
    x = (c + d * math.hypot(c, math.sqrt(den) * previous)) / den
    x = x * (1 + 1e-10) + 1e-25
    history = math.hypot(previous, x) * (1 + 1e-13)
    bound = (alpha + left * history) * (1 + 1e-12)
    assert c + d * history <= x and alpha + left * history <= bound
    return dict(
        included=bool(bound < available),
        loop=d,
        small_gain=small_gain,
        history_bound=history,
        jump_bound=x / lip,
        local_radius_m=bound,
    )


def centers(ctx, depth, sweeps, center_depth=3, *, hinge=False):
    ref = ctx.u.copy()
    ctx.u = ctx.u.copy()
    for i in range(sweeps + 1):
        actions, errors, counts, guards = integrate(
            ctx,
            depth if i == sweeps else min(depth, center_depth),
            hinge=hinge and i == sweeps,
        )
        if i == 0:
            idx = 834 - ctx.start
            discrepancy = np.linalg.norm(
                actions[idx] - ctx.direct["center_after_inverse_m"]
            )
            assert discrepancy <= errors[idx] + ctx.direct["direct_error_m"] + 1e-12
        if i < sweeps:
            for j, action in enumerate(actions):
                ctx.u[j, ctx.red.free] -= action
        print(f"completed center sweep {i} for {ctx.sign}", file=sys.stderr, flush=True)
    shifts = np.linalg.norm(ctx.u - ref, axis=1) * (1 + 1e-10)
    return actions, errors, counts, guards, shifts, discrepancy


def evaluate(
    ctx,
    depth,
    sweeps,
    *,
    split=False,
    center_depth=3,
    hinge=False,
    check_outside=False,
    cache=None,
):
    actions, errors, counts, guards, shifts, diff = centers(
        ctx, depth, sweeps, center_depth, hinge=hinge
    )
    if cache is not None:
        with open(cache, "xb") as stream:
            np.savez_compressed(
                stream,
                u=ctx.u,
                actions=actions,
                errors=errors,
                counts=counts,
                guards=guards,
                shifts=shifts,
                diff=diff,
            )
    base = inverse_defect(ctx)
    lip = math.hypot(ctx.kt, ctx.kn * ctx.mu) * (1 + 1e-9)
    gain = np.sqrt(np.concatenate([m[-1] for m in ctx.mesh])) * (1 + 1e-12)
    active = np.zeros(len(gain), bool)
    history = 0.0
    zero = np.zeros((len(gain), 2))
    past = zero, zero
    prev = ctx.prev
    radius = ctx.p13["previous_radius_m"]
    old = chain.face.expand(loc.box(ctx.mesh, prev), gain * radius)
    consecutive = ctx.start - 1
    steps = []
    for i, u in enumerate(ctx.u):
        step = ctx.start + i
        row = dict(step=step, shift_m=shifts[i], included=False)
        steps.append(row)
        available = R - shifts[i]
        outside = available <= 0
        if outside and not check_outside:
            row["reason"] = "center outside ball"
            break
        if outside:
            # Diagnostic only. A solution inside the original ball must lie
            # within R+shift of this center. Never count this as inclusion.
            available = R + shifts[i]
        center = loc.box(ctx.mesh, u)
        ball = chain.face.expand(center, gain * available)
        _, stick = chain.project(ball, past, ctx.kt, ctx.kn * ctx.mu)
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
        valid = (old[1][:, 2] < 0) & (ball[1][:, 2] < 0) & (stick | interior)
        if not valid.all():
            row.update(
                reason="open or unresolved substeps", unresolved=int((~valid).sum())
            )
            break
        active |= ~stick
        if split:
            (left, right, coupled), row["channels"] = transfer(ctx, active, split=True)
        else:
            left, right, coupled = transfer(ctx, active)
        guard = max(guards[i], ctx.row["inverse_test"]["force_guard_m"]) * 1.01
        action = np.linalg.norm(actions[i])
        residual = (action + errors[i]) * (1 + 1e-9) + guard
        outcome = enclosure(
            left, right, coupled, lip, residual, base, available, history
        )
        row.update(
            outcome,
            active=int(active.sum()),
            max_substeps=int(count.max()),
            unresolved=0,
            left=left,
            right=right,
            coupled=coupled,
            guard_m=guard,
            action_m=action,
            nominal_error_m=errors[i],
            previous_history=history,
        )
        if "local_radius_m" in outcome:
            row["image_nm"] = (shifts[i] + outcome["local_radius_m"]) * 1e9
        if outside:
            row["included"] = False
            if "local_radius_m" in row:
                row["lower_nm"] = (
                    max(0.0, shifts[i] * (1 - 3e-10) - row["local_radius_m"]) * 1e9
                )
            break
        if not outcome["included"]:
            break
        consecutive = step
        radius = outcome["local_radius_m"]
        history = outcome["history_bound"]
        old = chain.face.expand(center, gain * radius)
        past, _ = chain.project(old, past, ctx.kt, ctx.kn * ctx.mu)
        prev = u
    report = dict(
        sign=ctx.sign,
        start=ctx.start,
        stop=ctx.start + len(ctx.u) - 1,
        depth=depth,
        sweeps=sweeps,
        counts=counts,
        action_delta_834_m=diff,
        elastic_inverse_defect=base,
        lip=lip,
        steps=steps,
        consecutive=consecutive,
        total=4156,
        threshold=0.001,
        full_history_relative_upper=None,
    )

    if split:
        report.update(split=True, kt=ctx.kt, km=ctx.kn * ctx.mu)
    if hinge:
        report["hinge"] = True
    if check_outside:
        report["check_outside"] = True
    if center_depth != 3:
        report["center_depth"] = center_depth
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("sign", choices=("plus", "minus"))
    p.add_argument("--stop", type=int, default=844, choices=range(834, 861))
    p.add_argument("--depth", type=int, default=3, choices=range(7))
    p.add_argument("--sweeps", type=int, default=4, choices=range(1, 9))
    p.add_argument("--split", action="store_true")
    p.add_argument("--center-depth", type=int, default=3, choices=range(7))
    p.add_argument("--hinge", action="store_true")
    p.add_argument("--check-outside", action="store_true")
    p.add_argument("--cache")
    args = p.parse_args()
    ctx = load(args.sign, args.stop)
    mesh = extend(ctx)
    result = evaluate(
        ctx,
        args.depth,
        args.sweeps,
        split=args.split,
        center_depth=args.center_depth,
        hinge=args.hinge,
        check_outside=args.check_outside,
        cache=args.cache,
    )
    print(json.dumps(dict(result, mesh=mesh), indent=2, allow_nan=False))
