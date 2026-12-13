"""Re-evaluate signed residuals and the support along the old-to-new center vector."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from trace_bound import R, chain, load, loc, extend, factors, transfer
from verify_trace import audit
from nominal import mass


def signed_bounds(v, ct, A, history, left, remainder):
    # If the centered solution error is -action + A D_t* dh + w, then
    # v = shift - action, ||dh||<=history, ||w||<=remainder. Retain the
    # cross term in the radial bound. There is no sign assumption on dh.
    norm = np.linalg.norm(v)
    support = left
    if norm and ct is not None:
        padding = 1e-9 * np.linalg.norm(A) * np.linalg.norm(ct)
        support = min(left, np.linalg.norm(ct @ (A.T @ (v / norm))) + padding)
    along = support * history
    lower = max(0.0, norm * (1 - 2e-10) - along - remainder)
    upper = (
        math.sqrt(norm * norm + 2 * norm * along + (left * history) ** 2) * (1 + 2e-10)
        + remainder
    )
    return dict(
        signed_center_m=float(norm),
        support=float(support),
        lower_nm=float(lower * 1e9),
        upper_nm=float(upper * 1e9),
    )


def jump_action(blocks, action, kt, km, right):
    norm = np.linalg.norm(action)
    if not blocks[0]:
        return 0.0
    _, t, n = blocks
    nt = np.linalg.norm(np.vstack(t) @ action)
    nn = np.linalg.norm(np.vstack(n) @ action)
    return min(
        right * norm, (kt * nt + km * nn) / math.hypot(kt, km) + 1e-9 * right * norm
    )


def integrated_support(ctx, active, v):
    # Check the last adjoint via exact degree-eight Bernstein product moments,
    # independent of the Cholesky factors used for the bound.
    adjoint = ctx.A.T @ (v / np.linalg.norm(v))
    values = np.zeros(ctx.u.shape[1])
    values[ctx.red.free] = adjoint
    nodes = values.reshape(-1, 3)
    moment = mass()
    norm2 = 0.0
    for (sl, _, ids, *_), block in zip(ctx.red.blocks, ctx.mesh, strict=True):
        mask = active[sl]
        if not mask.any():
            continue
        jump = nodes[ids[1], :2] - nodes[ids[0], :2]
        coeff = block[1].reshape(-1, 15, 15)[mask] @ jump
        norm2 += block[-2][mask] @ ((moment @ coeff) * coeff).sum((1, 2))
    return math.sqrt(norm2)


def guard_gain(A, blocks, b):
    # For a force perturbation with ||df|| <= G, retain the original
    # displacement allowance ||A||_F G. On the trace use ||C A||_F G.
    if not blocks[0]:
        return 0.0
    C = np.vstack(blocks[0])
    return min(b, np.linalg.norm(C @ A) / np.linalg.norm(A) + 1e-9 * np.linalg.norm(C))


def run(record, cache, *, force=False, follow_local=False):
    if follow_local and not force:
        raise ValueError("local continuation needs force-space bounds")
    original = json.loads(record.read_text(encoding="utf-8"))
    last = audit(original)
    assert original["split"] and original["hinge"]
    ctx = load(original["sign"], original["stop"])
    mesh = extend(ctx)
    for k in ("leaf_count", "refined_patches", "previous_patches"):
        assert mesh[k] == original["mesh"][k]
    with np.load(cache, allow_pickle=False) as saved:
        u, actions, errors, guards, shifts = [
            saved[k] for k in ("u", "actions", "errors", "guards", "shifts")
        ]
        assert saved["counts"].tolist() == original["counts"]
        assert float(saved["diff"]) == original["action_delta_834_m"]
    assert u.shape == ctx.u.shape and np.isfinite(u).all()
    np.testing.assert_allclose(
        np.linalg.norm(u - ctx.u, axis=1) * (1 + 1e-10), shifts, atol=0, rtol=2e-14
    )
    fixed = np.ones(u.shape[1], bool)
    fixed[ctx.red.free] = False
    np.testing.assert_array_equal(u[:, fixed], ctx.u[:, fixed])
    gain = np.sqrt(np.concatenate([m[-1] for m in ctx.mesh])) * (1 + 1e-12)
    zero = np.zeros((len(gain), 2))
    active = np.zeros(len(gain), bool)
    prev = ctx.prev
    past = zero, zero
    radius = ctx.p13["previous_radius_m"]
    old = chain.face.expand(loc.box(ctx.mesh, prev), gain * radius)
    base = original["elastic_inverse_defect"]
    lip = original["lip"]
    history = 0.0
    rows = []
    tail = []
    consecutive = last
    for i in range(len(u)):
        ref = original["steps"][i] if i < len(original["steps"]) else None
        shift = shifts[i]
        step = ctx.start + i
        action = actions[i]
        guard = max(guards[i], ctx.row["inverse_test"]["force_guard_m"]) * 1.01
        if ref is None:
            assert force and step == rows[-1]["step"] + 1 and step > last + 1
            ref = dict(
                step=step,
                shift_m=shift,
                action_m=np.linalg.norm(action),
                guard_m=guard,
                nominal_error_m=errors[i],
            )
            tail.append(ref)
        assert ref["step"] == step and ref["shift_m"] == shift
        assert ref["guard_m"] == guard and ref["nominal_error_m"] == errors[i]
        assert math.isclose(ref["action_m"], np.linalg.norm(action), rel_tol=1e-13)
        # Use the enlarged local domain to test each previously unfinished row.
        # It contains every point of the original 10 nm ball.
        test = step > last
        available = R + shift if test else R - shift
        center = loc.box(ctx.mesh, u[i])
        ball = chain.face.expand(center, gain * available)
        _, stick = chain.project(ball, past, ctx.kt, ctx.kn * ctx.mu)
        delta = loc.box(ctx.mesh, u[i] - prev)
        pad = 1e-13 * (np.max(abs(u[i])) + np.max(abs(prev))) + 1e-90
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
        assert ((old[1][:, 2] < 0) & (ball[1][:, 2] < 0) & (stick | interior)).all()
        active |= ~stick
        blocks = factors(ctx, active)
        (a, b, c), _ = transfer(ctx, active, split=True, blocks=blocks)
        if not test:
            assert ref["active"] == int(active.sum())
            np.testing.assert_allclose(
                [a, b, c],
                [ref["left"], ref["right"], ref["coupled"]],
                rtol=1e-12,
                atol=0,
            )
        j = jump_action(blocks, action, ctx.kt, ctx.kn * ctx.mu, b)
        eps = (
            errors[i] * (1 + 1e-9)
            + guard
            + available * base
            + 1e-9 * np.linalg.norm(action)
        )
        extra = {}
        jump_eps = b * eps
        if force:
            # Recompute the force-space portion before applying the inverse.
            # All additional floors, rounding and integration remainders
            # keep their original displacement allowances.
            phase, t, _ = ctx.clock[i]
            _, _, _, _, guard_kn, _, _ = chain.assemble(
                ctx.red,
                u[i],
                phase,
                t,
                (zero, zero),
                (zero, zero),
                ctx.kn,
                ctx.kt,
                ctx.p13["guard_kn"],
            )
            in_force = guard_kn * np.linalg.norm(ctx.A)
            assert 0 <= in_force <= guards[i] <= guard
            gamma = guard_gain(ctx.A, blocks, b)
            jump_eps = (gamma * in_force + b * (eps - in_force)) * (1 + 1e-12)
            extra = dict(
                force_guard_kn=guard_kn,
                force_displacement_m=in_force,
                force_gain=gamma,
                jump_remainder=jump_eps,
            )
        y = lip * (j + jump_eps)
        d = lip * c
        gain_bound = base * a * b * lip + d * (1 - base)
        assert d < 1 and gain_bound < 1
        den = (1 - d) * (1 + d)
        x = (y + d * math.hypot(y, math.sqrt(den) * history)) / den
        x = x * (1 + 1e-10) + 1e-25
        h = math.hypot(history, x) * (1 + 1e-13)
        assert x >= y + d * h
        full = (np.linalg.norm(action) + eps + a * h) * (1 + 1e-12)
        assert full < available
        v = (u[i] - ctx.u[i])[ctx.red.free] - action
        ct = np.vstack(blocks[1]) if blocks[1] else None
        radial = signed_bounds(v, ct, ctx.A, h, a, eps)
        rows.append(
            dict(
                step=step,
                left=a,
                right=b,
                coupled=c,
                history=h,
                jump=x / lip,
                active=int(active.sum()),
                action_jump=j,
                remainder_m=eps,
                local_radius_m=full,
                shift_m=shift,
                action_m=np.linalg.norm(action),
                domain_m=available,
                small_gain=gain_bound,
                **extra,
                **radial,
            )
        )
        if test:
            integral = integrated_support(ctx, active, v)
            assert integral <= radial["support"]
            rows[-1]["moment_support"] = integral
            if shift >= R and step == last + 1:
                assert ref["active"] == int(active.sum())
                np.testing.assert_allclose(
                    [a, b, c],
                    [ref["left"], ref["right"], ref["coupled"]],
                    rtol=1e-12,
                    atol=0,
                )
                coarse = signed_bounds(v, ct, ctx.A, ref["history_bound"], a, eps)
                rows[-1]["previous_history_lower_nm"] = coarse["lower_nm"]
            if not force or (not follow_local and radial["upper_nm"] >= 10):
                break
            # The expanded domain was used to verify the contraction only.
            # Propagate the smaller local enclosure, never the whole R+shift.
            if step == consecutive + 1 and radial["upper_nm"] < 10:
                consecutive = step
            radius = full
        else:
            # Preserve the earlier certified support and history boxes unchanged.
            assert full <= ref["local_radius_m"] * (1 + 1e-12) and h <= ref[
                "history_bound"
            ] * (1 + 1e-12)
            radius = ref["local_radius_m"]
        old = chain.face.expand(center, gain * radius)
        past, _ = chain.project(old, past, ctx.kt, ctx.kn * ctx.mu)
        prev = u[i]
        history = h
    if follow_local:
        assert rows[-1]["step"] == original["stop"]
        return rows, tail, consecutive
    end = rows[-1]
    assert end["step"] == last + 1 + len(tail)
    verdict = (
        "inside"
        if end["upper_nm"] < 10
        else ("outside" if end["lower_nm"] > 10 else "unresolved")
    )
    return dict(
        sign=ctx.sign,
        record_sha256=hashlib.sha256(record.read_bytes()).hexdigest(),
        cache_sha256=hashlib.sha256(cache.read_bytes()).hexdigest(),
        prior=last,
        verdict=verdict,
        lip=lip,
        base=base,
        threshold=0.001,
        total=4156,
        full_history_relative_upper=None,
        rows=rows,
        **(
            {
                "force_transfer": True,
                "inverse_frobenius": np.linalg.norm(ctx.A),
                "tail": tail,
                "consecutive": consecutive,
            }
            if force
            else {}
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("requires assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("record", type=Path)
    cli.add_argument("cache", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--force-transfer", action="store_true")
    args = cli.parse_args()
    result = run(args.record, args.cache, force=args.force_transfer)
    with args.output.open("x", encoding="utf8", newline="\n") as f:
        print(json.dumps(result, indent=2, allow_nan=False), file=f)
    print(result["verdict"], result["rows"][-1])
