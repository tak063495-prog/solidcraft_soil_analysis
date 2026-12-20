"""Separate normal and transverse responses of a sliding correction."""

import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

import chain_balance as c
import direction_balance as db
import direction_bound as d
import numpy as np
import patch_moments as pm
import signed_response as sr
import sliding_transport as st
from chain_bounds import ROUND, WEIGHT_DEPTH, K, history_ratio, up
from coupled_gain import coupled, root
from jump_bounds import paired_response
from patch_response import coefficients
from slip_contraction import compliance

B = st.B
DEPTH = 5


def directions(lo, hi):
    if not 0 < lo <= hi:
        raise ValueError("positive sector required")

    def span(t):
        low = math.isqrt(B * B + t * t)
        return B * B // (low + 1), up(B * B, low), t * B // (low + 1), up(t * B, low)

    a, b = span(lo), span(hi)
    return [(x, y) for x in (b[0], a[1]) for y in (a[2], b[3])]


def gains(m, err, vertices):
    """Paired unit load -> radial slip driver and transverse jump."""
    (x, u), (y, v), (z, w) = m.tolist()
    # Compression is minus the normal jump, hence +3 Z / 2 below.
    # A linear functional's norm is convex over the sector rectangle.
    normal = max(
        (2 * (a * x + b * y) + 3 * B * z) ** 2 + (2 * (a * u + b * v) + 3 * B * w) ** 2
        for a, b in vertices
    )
    cross = max((a * y - b * x) ** 2 + (a * v - b * u) ** 2 for a, b in vertices)
    tangent_error = root(sum(k * k for k in err[:2].flat))
    return (
        root(normal, 4 * B * B)
        + tangent_error
        + root(9 * sum(k * k for k in err[2]), 4),
        root(cross, B * B) + tangent_error,
        coupled(m, err),
    )


def frame_gains(m, err, vertices):
    """Bounds for each incident axis of the fixed orthonormal frame."""
    (x, u), (y, v), (z, w) = m.tolist()
    padding = root(sum(k * k for k in err[:2].flat))
    normal = padding + root(9 * sum(k * k for k in err[2]), 4)
    result = []
    for p, q in ((15, 8), (-8, 15)):
        a, b, c = p * x + q * u, p * y + q * v, p * z + q * w
        r = max(abs(2 * (i * a + j * b) + 3 * B * c) for i, j in vertices)
        s = max(abs(i * b - j * a) for i, j in vertices)
        result.extend((up(r, 34 * B) + normal, up(s, 17 * B) + padding))
    return result


def directional_bound(old, first, matrices, den, rate, *, absolute=None):
    """Refine an already established force bound using orthogonal components."""
    direct, radial, transfer, r0, s0, r1, s1, t0, t1 = matrices
    a = old.copy()
    b = old.copy()
    # Both components are bounded by the norm. The first forcing is
    # independent of the feedback; bound each of its components by its norm.
    for it in range(301):
        x = np.minimum(a, first + up(r0 @ a + r1 @ b, den * B))
        y = np.minimum(b, first + up(s0 @ a + s1 @ b, den * B))
        if np.array_equal(x, a) and np.array_equal(y, b):
            break
        a, b = x, y
    bound = np.minimum(old, first + up(radial @ old, den * B))
    bound = np.minimum(
        bound, np.frompyfunc(lambda x, y: root(x * x + y * y), 2, 1)(a, b)
    )
    # The tightened net force may include cancellation under the integral.
    # Only the absolute slip integral can be multiplied by the global rate.
    fallback = old if absolute is None else absolute
    shift = np.minimum(rate * fallback, rate * (first + up(direct @ bound, den)))
    weighted = np.minimum(transfer @ bound, t0 @ a + t1 @ b)
    return np.minimum(shift, rate * first + up(weighted, den)), bound, it


def disk_support(c, d, a, b, radius):
    """Round up the support of a quadrant of a disk clipped by a rectangle."""
    if min(c, d, a, b, radius) < 0:
        raise ValueError("negative frame bound")
    if a * a + b * b <= radius * radius:
        return c * a + d * b
    norm2 = c * c + d * d
    if a < radius and (c * radius) ** 2 >= norm2 * a * a:
        return c * a + root(d * d * (radius * radius - a * a))
    if b < radius and (d * radius) ** 2 >= norm2 * b * b:
        return d * b + root(c * c * (radius * radius - b * b))
    return root(norm2 * radius * radius)


def joint_bound(old, first, matrices, den, rate, *, absolute=None):
    """Intersect the frame rectangle with the norm enclosure at every control."""
    _, radial, transfer, r0, s0, r1, s1, t0, t1 = matrices
    shift, bound, count = directional_bound(
        old, first, matrices, den, rate, absolute=absolute
    )
    a, b = bound.copy(), bound.copy()
    norm = np.frompyfunc(lambda x, y: root(x * x + y * y), 2, 1)
    # Both estimates are valid for every component, including when the
    # two columns are supported in different parts of the contact zone.
    r, s = norm(r0, r1), norm(s0, s1)
    for i in range(301):
        x = np.minimum(
            a, first + up(np.minimum(r0 * a + r1 * b, r * bound).sum(axis=1), den * B)
        )
        y = np.minimum(
            b, first + up(np.minimum(s0 * a + s1 * b, s * bound).sum(axis=1), den * B)
        )
        new = np.minimum(
            bound, np.minimum(norm(x, y), first + up(radial @ bound, den * B))
        )
        if np.array_equal(x, a) and np.array_equal(y, b) and np.array_equal(bound, new):
            break
        bound = new
        a, b = np.minimum(x, new), np.minimum(y, new)
    paired = np.frompyfunc(disk_support, 5, 1)(t0, t1, a, b, bound)
    weighted = np.minimum(transfer * bound, paired).sum(axis=1)
    return np.minimum(shift, rate * first + up(weighted, den)), bound, count + i


def clipped_transfer(radius, first, matrices, den, rate):
    """Bound transported feedback, keeping the external term separate.

    The signed force box encloses the net force, not the integral of the
    local slip norm. Intersect it with the frame bounds at each input,
    before applying the absolute, spatially varying transport operator.
    """
    if (
        den <= 0
        or not 0 <= rate <= B
        or min(radius) < 0
        or min(first) < 0
        or min(matrices.flat) < 0
    ):
        raise ValueError("invalid feedback bounds")
    _, radial, transfer, r0, s0, r1, s1, t0, t1 = matrices
    a, b = radius.copy(), radius.copy()
    support = np.frompyfunc(disk_support, 5, 1)
    norm = np.frompyfunc(lambda x, y: root(x * x + y * y), 2, 1)
    for _ in range(301):
        x = np.minimum(
            a, first + up(support(r0, r1, a, b, radius).sum(axis=1), den * B)
        )
        y = np.minimum(
            b, first + up(support(s0, s1, a, b, radius).sum(axis=1), den * B)
        )
        new = np.minimum(
            radius, np.minimum(norm(x, y), first + up(radial @ radius, den * B))
        )
        if (
            np.array_equal(x, a)
            and np.array_equal(y, b)
            and np.array_equal(new, radius)
        ):
            break
        radius = new
        a, b = np.minimum(x, new), np.minimum(y, new)
    weighted = np.minimum(transfer * radius, support(t0, t1, a, b, radius)).sum(axis=1)
    return rate * first + up(weighted, den)


def perpendicular_sum(r, s, loss):
    # Contributions along the trial and its normal are perpendicular for
    # each derivative. Take their norm before summing Bernstein products.
    norm = np.frompyfunc(lambda x, y: root(x * x + y * y), 2, 1)
    return norm(B * r, loss * s)


def operators(
    blocks,
    supports,
    ix,
    paired,
    *,
    endpoint=False,
    frame=False,
    orthogonal=False,
    signed_bound=None,
    past=None,
    local=False,
):
    if signed_bound is not None and (
        not endpoint or not orthogonal or len(supports) != 1
    ):
        raise ValueError("signed gain needs one endpoint")
    mesh = sorted(set().union(*(s.keys() for s in supports.values())))
    matrices = {j: np.zeros((9 if frame else 3, 25, 25), object) for j in supports}
    response, error = paired
    _, m = d.basis()[0]
    t = np.stack(blocks, axis=1) * (m * d.BOX.denominator)
    for face, patch in mesh:
        ids = ix[face]
        h, unit = coefficients(DEPTH, patch)
        q = t[face]
        for level in reversed(range(DEPTH)):
            q = q @ d.split()[(patch // 4**level) % 4].T
        err = m * d.BOX.denominator * 16**DEPTH + 2 * d.UNIT * d.BOX.numerator * abs(
            h
        ).sum(axis=1)
        old = d.local(q, err, project=True)
        if old == 0 and not endpoint:
            continue
        if old is None or old >= B:
            raise ValueError("bad sector")
        lo, hi = st.sector(q, err)[:2]
        if local:
            low = 3 * (q[1:, 2] - err).min(axis=1)
            lo, hi = st.turn_bounds(q, err, lo, hi, low, hull=True)
        vertices = directions(lo, hi)
        combined, radial, tangent, loss = st.rates(q, err, components=True, local=local)
        signed = (h @ response[ids].reshape(15, 150)).reshape(15, 3, 25, 2)
        pads = abs(h).sum(axis=1)[:, None, None, None] * error
        r, s, total = np.asarray(
            [
                [gains(v[:, k], e[:, k], vertices) for k in range(25)]
                for v, e in zip(signed, pads, strict=True)
            ],
            object,
        ).transpose(2, 0, 1)
        if frame:
            sin_max = up(max(abs(15 * b - 8 * a) for a, b in vertices), 17)
            axes = np.asarray(
                [
                    [frame_gains(v[:, k], e[:, k], vertices) for k in range(25)]
                    for v, e in zip(signed, pads, strict=True)
                ],
                object,
            ).transpose(2, 0, 1)
        last = None
        for j, masks in supports.items():
            mask = masks.get((face, patch))
            if not mask:
                continue
            i = j - d.STEP
            if mask != last:
                gram = abs(h).T @ pm.occupied(WEIGHT_DEPTH - DEPTH, mask)
                R, S, T = gram @ r, gram @ s, gram @ total
                if frame:
                    Rp, Sp, Rt, St = [gram @ values for values in axes]
                last = mask
            # For perturbations at j only, radial and transverse outputs
            # are orthogonal. The triangle bound below is also valid for
            # convolution with nonnegative Bernstein shape majorants.
            A = matrices[j]
            A[0, ids] += T
            if orthogonal:
                if not endpoint:
                    raise ValueError("expected a single endpoint")
                gain = gram @ perpendicular_sum(r, s, loss[i])
                gain = np.minimum(B * T, gain)
                A[1, ids] += gain
                if signed_bound is not None:
                    if sr.definite(q, err):
                        signed_bound.include(
                            ids,
                            h,
                            pm.occupied(WEIGHT_DEPTH - DEPTH, mask),
                            signed,
                            pads,
                            vertices,
                            r,
                            s,
                            loss[i],
                        )
                    else:
                        signed_bound.error[ids] += gain
            else:
                A[1, ids] += np.minimum(B * T, B * R + loss[i] * S)
            if past is not None and j in past:
                if sr.definite(q[: i + 2], err):
                    past[j].include(
                        ids,
                        h,
                        pm.occupied(WEIGHT_DEPTH - DEPTH, mask),
                        signed,
                        pads,
                        vertices,
                        r,
                        s,
                        loss[i],
                    )
                else:
                    past[j].error[ids] += np.minimum(B * T, B * R + loss[i] * S)
            if frame:
                # The radial output is aligned with the trial axis, the other
                # with its perpendicular. Dot each with the fixed frame axes.
                for h0, (Rj, Sj) in enumerate(((Rp, Sp), (Rt, St))):
                    A[3 + 2 * h0, ids] += B * Rj + up(sin_max * loss[i] * Sj, B)
                    A[4 + 2 * h0, ids] += sin_max * Rj + loss[i] * Sj
                    if not endpoint:
                        A[7 + h0, ids] += radial[i] * Rj + tangent[i] * Sj
            if endpoint:
                # No later step is available to attenuate this perturbation.
                # Use the current bound as a conservative fallback.
                A[2, ids] += np.minimum(B * T, B * R + loss[i] * S)
                continue
            A[2, ids] += np.minimum(
                min(old, combined[i]) * T, radial[i] * R + tangent[i] * S
            )
    den = (
        2
        * 4**WEIGHT_DEPTH
        * 16 ** (2 * (WEIGHT_DEPTH - DEPTH))
        * pm.DEN
        * unit**2
        * ROUND
    )
    return {j: K * m for j, m in matrices.items()}, den


def endpoint_operator(support, paired, *, blocks, ix, step):
    """Gain at the last step, including areas slipping for the first time."""
    if len(blocks) != step - d.STEP + 2:
        raise ValueError("expected complete history from the last sticking step")
    masks = pm.grouped_cells(support, DEPTH)[1]
    sign = sr.Signed() if step >= 864 else None
    out, den = operators(
        blocks,
        {step: masks},
        ix,
        paired,
        endpoint=True,
        orthogonal=step >= 863,
        signed_bound=sign,
        local=step >= 869,
    )
    full, radial, _ = out[step]
    old, unit = pm.operator(support, paired, metric=coupled)
    if unit != den or not np.array_equal(full, old) or np.any(radial > B * full):
        raise ValueError("incompatible response matrices")
    if sign is not None:
        radial = np.minimum(radial, K * sign.bound())
    return radial, den * B


def improve(old, first, operators, den, rate):
    if min(old) < 0 or min(first) < 0 or min(operators.flat) < 0 or not 0 <= rate < B:
        raise ValueError("invalid bounds")
    direct, radial, transfer = operators
    bound = old.copy()
    for it in range(301):
        x = np.minimum(bound, first + up(radial @ bound, den * B))
        if np.array_equal(bound, x):
            break
        bound = x
    fallback = rate * old
    full = rate * (first + up(direct @ bound, den))
    weighted = rate * first + up(transfer @ bound, den)
    return np.minimum(fallback, np.minimum(full, weighted)), bound, it


def preconditioned(sign, den, first):
    """Bound the paired force at an earlier, already verified endpoint."""
    import sys

    folder = str(Path(__file__).resolve().parent.parent / "2026-12-17-rc3")
    if folder not in sys.path:
        sys.path.insert(0, folder)
    from paired_inverse import enclosure, initial

    center, error = initial(
        {
            # Signed.linear_part stacks output rows before the input
            # coordinates, while initial expects input before output.
            "center": sign.center.reshape(25, 25, 2, 2).swapaxes(2, 3).reshape(25, 100),
            "radius": sign.error,
            "unit": B,
            "k": K,
            "den": den * B,
        }
    )
    return enclosure(center, error, first)


def compute(base, side, last, *, extend_feedback=False):
    # Historical runs through 877 are retained for reproducibility.
    # A signed response is only a net nodal force. Its later transfer
    # needs the independent check in rc9/verify_tail.py. For new runs
    # export only the unsigned prefix to that second pass.
    signed_history = last >= 864
    g = c.geometry()
    _, _, u, ids, other, ix, *_ = c.sources(g, side)
    layout = ids, other, ix
    source = d.source()["source"]
    cross = c.output(836).with_name("angular-836.json")
    if c.digest(cross) != db.ANGULAR:
        raise ValueError("angle data")
    hist, head = c.predecessors(
        last, source, angular=c.load(cross)["source"], replacements=db.prior_files(last)
    )
    pre = c.load(c.output(last).with_name(f"transport-{last}.json"))
    if pre["prior"] != head or pre["step"] != last:
        raise ValueError("transport identity")
    item = pre["sides"][side]
    free = np.isnan(g.constraint)
    meta = c.load(c.HERE / "duffy-6/comparison.json")["sides"][side]
    key, path, _ = c.records(base, side, 6, meta, ix, u, free)
    if key != item["record"]:
        raise ValueError("wrong path")
    support = c.Support(ix)
    supports = {}
    blocks = [d.controls(v, layout) for v in path[d.STEP - 2 : last]]
    for j in range(d.STEP, last):
        support.include(*c.coefficients(path[j - 1], *layout)[:2])
        if j > d.STEP:
            row = hist[j]["sides"][side]
            if (
                row["after"]["status"] != "below"
                or len(support.cells) != row["possible_cells"]
            ):
                raise ValueError("different support")
        if 846 <= j and (last < 878 or j < 864):
            supports[j] = pm.grouped_cells(support, DEPTH)[1]
    print(side, "verified support", len(support.cells), flush=True)
    paired = paired_response(g, layout, compliance(g, layout)[0])
    frame = last >= 863
    # Separate load boxes are available from step 846. Bound the signed
    # response of every such box, retaining the old operator as a fallback.
    if extend_feedback and last < 875:
        raise ValueError("comparison requires a recent history")
    past = {j: sr.Signed() for j in supports if signed_history}
    ops, den = operators(
        blocks,
        supports,
        ix,
        paired,
        frame=frame,
        past=past,
        local=signed_history,
    )
    for j, sign in past.items():
        ops[j][1] = np.minimum(ops[j][1], K * sign.bound())
    print(side, "assembled", flush=True)
    rows = [hist[j]["sides"][side]["outgoing"] for j in range(d.STEP + 1, last)]
    factors = item["factors_ppb"]
    original = st.propagate(rows, factors)
    if original.tolist() != item["incoming"]:
        raise ValueError("different incoming")
    if signed_history:
        fine = st.certify(blocks, depth=5, local=True)["factors_ppb"]
        factors = [min(u, v) for u, v in zip(factors, fine, strict=True)]
    weights = [max(factors[:2]), *factors[2:]]
    table = []
    total = np.zeros(25, object)
    for j, (v, rate) in enumerate(
        zip(
            np.diff(
                np.asarray(rows, object), axis=0, prepend=np.zeros((1, 25), object)
            ),
            weights,
            strict=True,
        ),
        d.STEP + 1,
    ):
        if last >= 878 and j == 864:
            return {
                "side": side,
                "step": last,
                "prior": head,
                "original": item["history_upper"],
                "rates": factors,
                "terms": table,
            }
        if j in ops:
            a = hist[j]["sides"][side]["load_bounds"]
            first = np.minimum(
                a["displacement"], np.asarray(a["center"], object) + a["paired"]
            )
            refine = (
                joint_bound if last >= 869 else directional_bound if frame else improve
            )
            current = v
            if j in past:
                # The earlier endpoint exists. Repeated inclusion tightens
                # its force ball even without proving a new contraction.
                for _ in range(300):
                    new = np.minimum(current, first + up(ops[j][1] @ current, den * B))
                    if np.array_equal(new, current):
                        break
                    current = new
            if signed_history:
                shift, bound, count = joint_bound(
                    current, first, ops[j], den, rate, absolute=v
                )
            else:
                shift, bound, count = refine(current, first, ops[j], den, rate)
            if last >= 878:
                table.append(
                    {
                        "step": j,
                        "original": v.tolist(),
                        "previous_scaled": shift.tolist(),
                    }
                )
                total += shift
                continue
            comparison = {}
            if j in past:
                factor, box = preconditioned(past[j], den, first)
                # Only the paired-force feedback is tightened. Keep the
                # original transport estimate as a componentwise fallback.
                # Never attenuate the signed force box itself as a slip field.
                trial = rate * first + up(ops[j][2] @ box, den)
                trial = np.minimum(
                    trial,
                    clipped_transfer(np.minimum(bound, box), first, ops[j], den, rate),
                )
                comparison = {
                    "factor_ppb": factor,
                    "response": box.tolist(),
                    "previous_scaled": shift.tolist(),
                    "candidate_scaled": trial.tolist(),
                }
                shift = np.minimum(shift, trial)
            table.append(
                {
                    **comparison,
                    "step": j,
                    "original": v.tolist(),
                    "refined": bound.tolist(),
                    "updates": count,
                    "scaled": shift.tolist(),
                }
            )
            print(
                side,
                j,
                round(sum(bound) / sum(v), 4),
                round(sum(shift) / sum(v) / rate, 4),
                flush=True,
            )
        else:
            shift = v * rate
        total += shift
    after = up(total, B)
    f, q = d.integers(g.load)
    scale = Fraction(f @ f, q * q)
    result = {
        "prior": head,
        "step": last,
        "side": side,
        "original": item["history_upper"],
        "incoming": after.tolist(),
        **({"rates": factors} if signed_history else {}),
        "terms": table,
        "history_upper": history_ratio(after, scale),
    }
    print(side, result["original"], result["history_upper"], flush=True)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("base", type=Path)
    p.add_argument("side", choices=("plus", "minus"))
    p.add_argument("dest", type=Path)
    p.add_argument("--step", type=int, default=856)
    args = p.parse_args()
    result = compute(args.base, args.side, args.step)
    with args.dest.open("x", encoding="utf8", newline="\n") as s:
        json.dump(result, s, indent=2)
        s.write("\n")
