"""Integrate a derivative only after transporting it to the destination.

A net nodal force can be small by cancellation. Its norm is not an upper
bound on the integral of the local slip norm. Keep two separate operators
for the instantaneous feedback and for the later transported response.
"""

import argparse
import gzip
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [
    str(HERE.parent / p) for p in ("2026-12-12-contact-trace", "2026-12-17-rc3")
]
import numpy as np
import transport_response as tr
from transport_response import (
    DEPTH,
    ROUND,
    WEIGHT_DEPTH,
    B,
    K,
    c,
    coefficients,
    compliance,
    d,
    db,
    paired_response,
    pm,
    root,
    sr,
    st,
    up,
)

# isort: split
from paired_inverse import SCALE, initial
from products import quantize


def coefficients_over_time(q, err, *, destination=False):
    rho, sine, loss = st.rates(q, err, local=True, angular=True)
    # Once a point slips, every later update is sliding. The tangent
    # transport multiplies transverse components by rho * cos(turn).
    # Use the longest remaining product as a lower bound for every prefix.
    product = B
    lo = {}
    hi = {}
    ceiling = B
    for i in reversed(range(len(rho))):
        if not 0 <= sine[i] < B:
            raise ValueError("unexpected turn")
        product = (
            product * (B - loss[i + 1]) * math.isqrt(B * B - sine[i] ** 2) // (B * B)
        )
        low = B - rho[i - 1] if i and sr.definite(q[: i + 1], err) else 0
        lo[i] = low * product // B
        # The lower bound is common to every prefix. For a known final
        # increment we can also use the upper product of ALL later
        # sliding projections. This bound must never be used earlier.
        if destination:
            ceiling = up(ceiling * rho[i], B)
        hi[i] = up(ceiling * loss[i], B)
        sine[i] = up(ceiling * sine[i], B)
        if not 0 <= lo[i] <= hi[i] <= loss[i] <= B:
            raise ValueError("incompatible transverse ranges")
    if destination:
        return sine, loss, lo, hi
    return sine, loss, lo


def transverse(m, pad, vertices, s):
    # Linearize v_k (v_j^T M) around a common rational vector v.
    # Both perpendicular directions are in the rotated sector rectangle.
    x, y = [(min(v) + max(v)) // 2 for v in zip(*vertices, strict=True)]
    size = root(x * x + y * y)
    delta = root(max((x - a) ** 2 + (y - b) ** 2 for a, b in vertices))
    row = x * m[:, 1] - y * m[:, 0]
    matrix = np.stack((-y * row, x * row), axis=2).reshape(15, 100)
    norm = sr.sqrt_up(((abs(m[:, :2]) + pad[:, :2]) ** 2).sum(axis=(1, 3)))
    noise = sr.sqrt_up((pad[:, :2] ** 2).sum(axis=(1, 3)))
    rem = delta * s + up(size * (delta * norm + size * noise), B)
    return matrix, rem


def assemble(
    blocks, supports, ix, paired, *, destination=False, include=None, terminal=False
):
    mesh = sorted(set().union(*(s.keys() for s in supports.values())))
    response, error = paired
    _, m = d.basis()[0]
    t = np.stack(blocks, axis=1) * (m * d.BOX.denominator)
    current = {j: sr.Signed() for j in supports}
    future = {j: sr.Signed() for j in supports}
    for n, (face, patch) in enumerate(mesh):
        if n % 100 == 0:
            print("patch", n, len(mesh), flush=True)
        ids = ix[face]
        h, unit = coefficients(DEPTH, patch)
        q = t[face]
        for level in reversed(range(DEPTH)):
            q = q @ d.split()[(patch // 4**level) % 4].T
        err = m * d.BOX.denominator * 16**DEPTH + 2 * d.UNIT * d.BOX.numerator * abs(
            h
        ).sum(axis=1)
        old = d.local(q, err, project=True)
        if old is None or old >= B:
            raise ValueError("bad sector")
        if old == 0 and not terminal:
            continue
        low = 3 * (q[1:, 2] - err).min(axis=1)
        vertices = tr.directions(
            *st.turn_bounds(q, err, *st.sector(q, err)[:2], low, hull=True)
        )
        if include is not None:
            rho, _, _ = st.rates(q, err, local=True, angular=True)
        if destination:
            sine, loss, lo, hi = coefficients_over_time(q, err, destination=True)
        else:
            sine, loss, lo = coefficients_over_time(q, err)
            hi = loss
        signed = (h @ response[ids].reshape(15, 150)).reshape(15, 3, 25, 2)
        pads = abs(h).sum(axis=1)[:, None, None, None] * error
        r, s, total = np.asarray(
            [
                [tr.gains(v[:, k], e[:, k], vertices) for k in range(25)]
                for v, e in zip(signed, pads, strict=True)
            ],
            object,
        ).transpose(2, 0, 1)
        mat, rem = sr.linear_part(signed, pads, vertices, r, s, 0)
        trans, trem = transverse(signed, pads, vertices, s)
        last = None
        for j, masks in supports.items():
            mask = masks.get((face, patch))
            if not mask:
                continue
            i = j - d.STEP
            if mask != last:
                weights = pm.occupied(WEIGHT_DEPTH - DEPTH, mask)
                gram = abs(h).T @ weights
                fixed = h.T @ weights
                R, S, T, E, F = [gram @ a for a in (r, s, total, rem, trem)]
                center = fixed @ mat
                tangent = fixed @ trans
                last = mask
            now = current[j]
            if include is not None:
                include(now, ids, q, err, i, loss, center, tangent, R, S, E, F, rho)
            elif sr.definite(q[: i + 2], err):
                now.center[ids] += center
                now.error[ids] += E + loss[i] * S
            else:
                now.error[ids] += np.minimum(B * T, B * R + loss[i] * S)
            if terminal:
                continue
            later = future[j]
            # The radial component survives the first projection only
            # through sin(turn). For the transverse component bound all
            # later products in [lo/B,hi/B] and integrate their midpoint.
            mid = (lo[i] + hi[i]) // 2
            later.center[ids] += mid * tangent
            later.error[ids] += sine[i] * R + (hi[i] - mid) * S + up(mid * F, B)
    den = (
        2
        * 4**WEIGHT_DEPTH
        * 16 ** (2 * (WEIGHT_DEPTH - DEPTH))
        * pm.DEN
        * unit**2
        * ROUND
    )
    for j, now in current.items():
        later = future[j]
        C, E = initial(
            {
                "center": now.center,
                "radius": now.error,
                "unit": B,
                "k": K,
                "den": den * B,
            }
        )
        raw = later.center.reshape(25, 25, 2, 2).transpose(0, 3, 1, 2).reshape(50, 50)
        D, F = quantize(SCALE * K * raw, SCALE * K * B**2 * later.error, den * B**3)
        yield j, [v.tolist() for v in (C, E, D, F)]


def generate(base, side, last, *, destination=False, include=None):
    g = c.geometry()
    _, _, u, ids, other, ix, *_ = c.sources(g, side)
    layout = ids, other, ix
    cross = c.output(836).with_name("angular-836.json")
    if c.digest(cross) != db.ANGULAR:
        raise ValueError("angular")
    hist, head = c.predecessors(
        last,
        d.source()["source"],
        angular=c.load(cross)["source"],
        replacements=db.prior_files(last),
    )
    meta = c.load(c.HERE / "duffy-6/comparison.json")["sides"][side]
    key, path, _ = c.records(base, side, 6, meta, ix, u, np.isnan(g.constraint))
    support = c.Support(ix)
    blocks = [d.controls(v, layout) for v in path[d.STEP - 2 : last]]
    supports = {}
    for j in range(d.STEP, last):
        support.include(*c.coefficients(path[j - 1], *layout)[:2])
        if j >= 846:
            row = hist[j]["sides"][side]
            if (
                row["record"] != key
                or row["after"]["status"] != "below"
                or len(support.cells) != row["possible_cells"]
            ):
                raise ValueError("different support")
            supports[j] = pm.grouped_cells(support, DEPTH)[1]
    paired = paired_response(g, layout, compliance(g, layout)[0])
    return {
        "side": side,
        "last": last,
        "prior": head,
        **({"target_only": True} if destination else {}),
        "items": dict(
            assemble(
                blocks, supports, ix, paired, destination=destination, include=include
            )
        ),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("base", type=Path)
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("dest", type=Path)
    cli.add_argument("--last", type=int, default=878)
    cli.add_argument("--destination", action="store_true")
    opts = cli.parse_args()
    data = generate(opts.base, opts.side, opts.last, destination=opts.destination)
    opts.dest.write_bytes(
        gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
    )
