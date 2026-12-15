"""Enclose a spatial and temporal L2 slip difference on two saved P4 paths."""

import argparse
import hashlib
import math
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from contact_travel import UNIT, build, ceil_sqrt, coefficients, integrate
from duffy_pair import accepted
from normal_opening import FACES
from normal_paths import P8, sources
from normal_rational import CHILDREN, split
from open_field import strict_open, term
from pressure_exact import check_layout
from pressure_report import HASHES, HERE, digest, geometry, load, write
from stick_prefix import cone

U = 1 << 40
SINGLE = U // 20000
COARSE = 3
ROOT = HERE / "contact-travel"


def outer(x, y):
    # Floating point is just a guess. Prove the rounded result in i64.
    if min(x.min(), y.min()) < 0 or max(x.max(), y.max()) >= 1 << 30:
        raise ValueError("unsafe norm")
    sq = x * x + y * y
    r = np.sqrt(sq).astype(np.int64)
    if r.min() < 0 or r.max() >= 1 << 31:
        raise ValueError("unsafe square root")
    r += r * r < sq
    if np.any(r * r < sq):
        raise ValueError("invalid square root")
    return r


def subdivide(values, levels):
    if (
        not 0 <= levels <= 9
        or values.dtype != np.int64
        or values.shape[1:] != (2, 3, 15)
        or values.min() < -(1 << 37)
        or values.max() > 1 << 37
    ):
        raise ValueError("unsafe restriction")
    maps = split().astype(np.int64).transpose(0, 2, 1)
    for _ in range(levels):
        values = ((values.reshape(-1, 1, 6, 15) @ maps) >> 4).reshape(-1, 2, 3, 15)
    return values


def endpoint(values, width):
    # Norm of the difference of the two centers, and absolute radius difference.
    gap = abs(values[:, 0] - values[:, 1]) + width
    dt = outer(gap[:, 0], gap[:, 1]).max(axis=1)
    dr = (3 * gap[:, 2].max(axis=1) + 1) // 2
    return dt, dr


def counts(start, end, width):
    # On each cell prove either both one substep, or both two.
    change = end - start
    lower = np.maximum(0, np.maximum(change.min(axis=3), -change.max(axis=3)) - width)
    upper = abs(change).max(axis=3) + width
    # Only compare with the first two multiples of the material width.
    low = np.minimum(lower, 2 * SINGLE + 4)
    high = np.minimum(upper, 2 * SINGLE + 4)
    a = (low * low).sum(axis=2).min(axis=1)
    b = (high * high).sum(axis=2).max(axis=1)
    one = b <= SINGLE**2
    two = (a >= (SINGLE + 1) ** 2) & (b <= (2 * SINGLE) ** 2)
    return one, two


def advance(start, end, width, state, *, signed_travel_bound=None):
    """Per cell, absolute bounds on differences of T, E, T-t and t-E."""
    t0, e0, a0, l0 = state
    one, two = counts(start, end, width)
    dt, dr = endpoint(end, width)
    dt0, dr0 = endpoint(start, width)
    x, y = term(start, end, 0, 1, width).T
    if signed_travel_bound is not None:
        if (
            signed_travel_bound.shape != (len(start), 2)
            or signed_travel_bound.dtype != np.int64
            or (signed_travel_bound < 0).any()
        ):
            raise ValueError("invalid travel difference")
        x, y = np.minimum(np.column_stack((x, y)), signed_travel_bound).T
    v = outer(x, y)
    old, new = start[:, :, 2], end[:, :, 2]
    cap = (3 * np.maximum(0, new.max(axis=2) + width).sum(axis=1) + 1) // 2
    # If either endpoint is open at the end, |delta E| <= |delta R|.
    # If either starts open, compare the other path with a zero initial
    # elastic vector. For that initial condition subdivision is immaterial.
    single = outer(e0 + v, dr)
    initial = e0 + outer(v, dr)
    # If all four gaps are positive, the velocity difference is constant.
    # In the two-substep case the midpoint perturbation of R is bounded
    # by the mean of the two endpoint bounds.
    half = (v + 1) // 2
    double = outer(outer(e0 + half, (dr0 + dr + 1) // 2) + half, dr)
    closed = (old.min(axis=(1, 2)) >= 0) & (new.min(axis=(1, 2)) >= 0)
    possible = (old.max(axis=(1, 2)) + width > 0) & (new.max(axis=(1, 2)) + width > 0)
    both = np.where(two, double, cap)
    elastic = np.minimum(
        cap, np.where(one, single, np.maximum(initial, np.where(possible, both, 0)))
    )
    # On a closed increment A=T-t is constant; L=t-E is the projection
    # of its previous value onto a disk centered at t with radius R.
    # Accumulate squared perturbations, including the midpoint if present.
    energy = outer(l0, dt + dr)
    mid = (dt0 + dt + dr0 + dr + 1) // 2
    energy = np.where(two, outer(energy, mid), energy)
    travel = np.where(closed, np.minimum(t0 + v, a0 + dt), t0 + v)
    offset = np.where(closed, np.minimum(a0, travel + dt), travel + dt)
    local = np.where(
        closed & (one | two), np.minimum(energy, elastic + dt), elastic + dt
    )
    elastic = np.minimum(elastic, local + dt)
    ambiguous = ~one & ~two & possible & (cap > 0)
    return (travel, elastic, offset, local), int(ambiguous.sum())


def ref_lower(box, new):
    # Unit square. The mean of the positive part is bounded by the
    # mean of positive Bernstein coefficients, also on a mixed cell.
    p, d, _ = new
    radius = (3 * max(0, sum(max(0, k) for k in p[:, 2].flat)) * U + 60 * d - 1) // (
        60 * d
    )
    if any(a > b for a, b in box):
        raise ValueError("invalid signed integral")
    length = math.isqrt(sum(max(0, a, -b) ** 2 for a, b in box))
    return max(0, length * U // UNIT - radius)


def spatial(upper):
    # Guard the sum of squares before reducing it in fixed precision.
    if upper.min() < 0 or upper.max() >= 1 << 30:
        raise ValueError("unsafe slip difference")
    v = upper * upper
    if int(v.max()) * len(v) < 1 << 63:
        return int(v.sum())
    return sum(map(int, v))


def probes(g, side, depth, anchors, folders=(P8, HERE / "duffy-6")):
    """Independent finite replay check. These samples never enter the bounds."""
    triangles = FACES
    for _ in range(depth):
        triangles = ((np.array(CHILDREN) / 2) @ triangles[:, None]).reshape(-1, 3, 2)
    a, b, c = triangles.transpose(1, 0, 2)
    inverse = np.linalg.inv(np.stack((b - a, c - a), axis=2))
    cells = []
    for point in g.positions:
        weight = np.einsum("kij,kj->ki", inverse, point[:2] - a)
        ids = np.flatnonzero(
            (weight.min(axis=1) >= -1e-13) & (weight.sum(axis=1) <= 1 + 1e-13)
        )
        if not len(ids):
            raise ValueError("probe outside contact face")
        cells.append(ids)
    pt, cell = np.concatenate(
        [np.array([(i, k) for k in ids]) for i, ids in enumerate(cells)]
    ).T
    data = []
    for base in folders:
        with np.load(base / side / "principal.npz", allow_pickle=False) as record:
            np.testing.assert_array_equal(record["position"], g.positions)
            data.append(record["slip"])
    gap = np.linalg.norm(data[0] - data[1], axis=2)
    if gap.shape != (448, 72) or not np.isfinite(gap).all():
        raise ValueError("unexpected replay")
    by_step = dict(zip(anchors, gap, strict=True))

    def check(step, upper):
        if step - 1 in by_step and np.any(by_step.pop(step - 1)[pt] * U > upper[cell]):
            raise ValueError(f"finite probe exceeds spatial enclosure at {step}")

    return check, by_step


def difference_rows(left, right, depth, stop, probe):
    """Follow both paths from rest, without choosing any reference norm."""
    repeat = 4 ** (depth - COARSE)
    n = 2 * 4**depth
    empty = np.zeros(n, dtype=np.int64)
    previous = None
    fine = None
    before = None
    results = []
    for step, (p, q) in enumerate(zip(left, right, strict=True), 1):
        if step % 32 == 1 and stop.exists():
            raise InterruptedError("stopped between displacement blocks")
        if step <= 829:
            if any(cone(data[0])[0] != "inside" for data in (p, q)):
                raise ValueError("uncertified sticking prefix")
            probe(step, empty)
            results.append((0, 0, 0))
            if step < 829:
                continue
        kind = (
            "closed"
            if all(v[-1] in ("compression", "zero") for v in (p, q))
            else "mixed"
        )
        if all(v[-1] == "open" for v in (p, q)) and all(
            strict_open(v[0][:, 2]) for v in (p, q)
        ):
            kind = "open"
        raw = np.stack([v * U // d for v, d, _ in (p, q)], axis=1)
        if any(abs(x) > 1 << 37 for x in raw.flat):
            raise ValueError("coefficient overflow")
        current = subdivide(raw.astype(np.int64), COARSE)
        if previous is None:
            dt, _ = endpoint(current, COARSE + 1)
            travel = elastic = np.repeat(dt, repeat)
            state = travel, elastic, empty, empty
            previous, before = current, kind
            continue
        ambiguous = 0
        previous_fine, fine = fine, None
        if (
            kind == before == "closed"
            and counts(previous, current, COARSE + 1)[0].all()
        ):
            dt, dr = endpoint(current, COARSE + 1)
            offset, local = state[2:]
            local = outer(local, np.repeat(dt + dr, repeat))
            jump = np.repeat(dt, repeat)
            state = offset + jump, local + jump, offset, local
        elif kind == before == "open":
            # T and E do not change. A and L must still use the new t.
            dt, _ = endpoint(current, COARSE + 1)
            jump = np.repeat(dt, repeat)
            state = state[0], empty, state[0] + jump, jump
        else:
            fine = subdivide(current, depth - COARSE)
            state, ambiguous = advance(
                previous_fine
                if previous_fine is not None
                else subdivide(previous, depth - COARSE),
                fine,
                depth + 1,
                state,
            )
        previous, before = current, kind
        travel, elastic, offset, local = state
        upper = np.minimum(travel + elastic, offset + local)
        bound = spatial(upper)
        probe(step, upper)
        results.append((bound, int(upper.sum()), ambiguous))
    return results


def rows(left, right, means, depth, stop, probe):
    right = list(right)
    values = difference_rows(left, right, depth, stop, probe)
    return [
        (sq, total, 0 if i <= 829 else ref_lower(box, q), ambiguous)
        for i, ((sq, total, ambiguous), box, q) in enumerate(
            zip(values, means, right, strict=True), 1
        )
    ]


def stats(rows, indices, n):
    selected = [rows[i] for i in indices]
    sq = sum(x for x, _, _, _ in selected)
    signed = sum(k * k for _, k, _, _ in selected)
    ref = n * sum(y * y for _, _, y, _ in selected)
    result = {
        "steps": len(selected),
        "upper_square": sq,
        "lower_square": ref,
        "relative_upper_ppb": ceil_sqrt(Fraction(sq * 10**18, ref)) if ref else None,
        "within_one_per_mille": sq * 10**6 <= ref if ref else None,
        "signed_upper_square": signed,
        "signed_relative_upper_ppb": ceil_sqrt(Fraction(signed * 10**18, n * ref))
        if ref
        else None,
        "signed_within_one_per_mille": signed * 10**6 <= n * ref if ref else None,
        "steps_bounded": sum(
            x * 10**6 <= n * y * y and y > 0 for x, _, y, _ in selected
        ),
        "uncertain_counts_cells": sum(z for _, _, _, z in selected),
    }
    return result


HEADER = "side,step,stage,anchor,field_square_sum,norm_sum,reference_lower,uncertain_counts_cells"


def groups(clock):
    group = {
        "all": range(len(clock)),
        "anchors": np.flatnonzero((clock[:, 1] * 64) % 1 == 0),
    }
    if len(group["anchors"]) != 448 or set(clock[:, 0]) != set(range(7)):
        raise ValueError("unexpected observation clock")
    group.update({f"stage_{k}": np.flatnonzero(clock[:, 0] == k) for k in range(7)})
    return group


def run(six, work, depth, check, output):
    csv = output.with_suffix(".csv")
    if (
        not 3 <= depth <= 8
        or output.suffix != ".json"
        or (not check and (csv.exists() or output.exists()))
    ):
        raise ValueError("invalid depth or output pair")
    stop = work / "stop"
    if stop.exists():
        raise InterruptedError("stop requested")
    work.mkdir(parents=True, exist_ok=True)
    g = geometry()
    lines = [HEADER]
    out = {
        "depth": depth,
        "units_per_metre": U,
        "cells": 2 * 4**depth,
        "sides": {},
        "continuum_equilibrium_certified": False,
        "absolute_error_upper": None,
    }
    with TemporaryDirectory(dir=work) as tmp:
        exe, out["integration_source"] = build(Path(tmp))
        for side in HASHES:
            clock, _, u, ids, other, ix, *_ = sources(g, side)
            check_layout(g, ids, other, ix)
            data = []
            keys = {}
            for label, path in (
                ("p8", HERE / "traction-history.json"),
                ("6", six / side / "record.json"),
            ):
                keys[label] = digest(path)
                if (
                    keys[label]
                    != load(ROOT / f"travel-{label}-9.json")["sides"][side]["record"]
                ):
                    raise ValueError("different displacement history")
                values = u if label == "p8" else accepted(six, side, ix, 6)["u"]
                if len(values) != len(clock) or len(clock) != 4156:
                    raise ValueError("incomplete history")
                block = []
                for i, v in enumerate(values):
                    if i % 128 == 0 and stop.exists():
                        raise InterruptedError("stopped during polynomial conversion")
                    block.append(coefficients(v, ids, other, ix))
                data.append(block)
            means, *_ = integrate(exe, 6, data[1], stop)
            masks = groups(clock)
            probe, pending = probes(g, side, depth, masks["anchors"])
            table = rows(*data, means, depth, stop, probe)
            if pending:
                raise ValueError("incomplete probe comparison")
            anchors = set(masks["anchors"])
            for i, row in enumerate(table):
                lines.append(
                    ",".join(
                        map(
                            str,
                            (side, i + 1, int(clock[i, 0]), int(i in anchors), *row),
                        )
                    )
                )
            stats_by = {
                key: stats(table, idx, out["cells"]) for key, idx in masks.items()
            }
            print(side, stats_by["all"], stats_by["anchors"], flush=True)
            out["sides"][side] = {
                "records": keys,
                "groups": stats_by,
                "probes": len(anchors) * 72,
            }
    raw = ("\n".join(lines) + "\n").encode()
    out["csv"] = hashlib.sha256(raw).hexdigest()
    if check:
        if csv.read_bytes() != raw:
            raise ValueError("different step bounds")
    else:
        with csv.open("xb") as f:
            f.write(raw)
    write(out, output, check)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("six", "work", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--depth", type=int, choices=range(COARSE, 9), default=6)
    cli.add_argument("--check", action="store_true")
    run(**vars(cli.parse_args()))
