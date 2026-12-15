"""Bound cross terms of center, contact quadrature and inherited paired forces."""

from fractions import Fraction

import numpy as np
from face_equilibrium import LIMIT
from first_slip import ATTO
from project_loads import weighted_rows
from slip_transfer import ceil_root


def difference(values, free, layout):
    # Contact errors are equal and opposite and have no z component.
    a, b = layout[:2]
    if (
        values.shape != (600,)
        or values.dtype != object
        or any(type(n) is not int for n in values)
        or free.shape != (750,)
        or free.dtype != bool
        or free.sum() != 600
        or any(
            i.shape != (25,) or i.dtype.kind not in "iu" or min(i) < 0 or max(i) >= 250
            for i in (a, b)
        )
        or len(set(a) | set(b)) != 50
        or not all(free.reshape(250, 3)[i, :2].all() for i in (a, b))
    ):
        raise ValueError("invalid free contact pairs")
    r = np.zeros(750, object)
    r[free] = values
    xy = r.reshape(250, 3)[:, :2]
    return xy[a] - xy[b]


def cross_bounds(diff, unit, prior, parts, coefficient):
    """Absolute upper bounds on C·H, C·Q and H·Q in squared force units."""
    if (
        diff.shape != (25, 2)
        or diff.dtype != object
        or any(type(x) is not int for x in diff.flat)
        or type(unit) is not int
        or unit <= 0
        or prior.shape != (25,)
        or prior.dtype != object
        or any(type(n) is not int or n < 0 for n in prior)
        or not isinstance(coefficient, Fraction)
        or coefficient <= 0
    ):
        raise ValueError("invalid paired error terms")
    ch = sum(
        p * ceil_root(x * x + y * y) for p, (x, y) in zip(prior, diff, strict=True)
    )
    cq = hq = 0
    for weight, h in parts:
        if (
            type(weight) is not int
            or weight < 0
            or h.shape != (15, 25)
            or h.dtype != object
            or any(type(x) is not int for x in h.flat)
        ):
            raise ValueError("invalid projected moment error")
        r = h @ diff
        cq += weight * ceil_root(max((r * r).sum(axis=1)))
        # Each H·Q pair contributes on both sides of the interface.
        hq += 2 * weight * max(abs(h) @ prior)
    return Fraction(ch, unit * ATTO), coefficient * cq / unit, coefficient * hq / ATTO


def refine_cross(terms, diff, unit, prior, radius, witness):
    """Use the paired norm also on the two cross terms involving quadrature."""
    ch, cq, hq = terms
    square = (radius * ATTO) ** 2 / 2
    cq_ball = ceil_root(square * Fraction(sum((diff * diff).flat) * ATTO**2, unit**2))
    hq_ball = ceil_root(square * (prior @ prior))
    _, split = weighted_rows(prior[None, :], radius, witness)
    return (
        ch,
        min(cq, Fraction(cq_ball, ATTO**2)),
        min(hq, Fraction(2 * min(hq_ball, split[0]), ATTO**2)),
    )


def tighten(desc, result, free, layout, prior, witness, *, refine=False):
    values, unit, radius, scale = result
    if (
        len(witness) != 1
        or not isinstance(radius, Fraction)
        or radius < 0
        or not isinstance(scale, Fraction)
        or scale < 1
    ):
        raise ValueError("missing projection or invalid force scale")
    parts, coefficient = witness[0]
    if not parts and radius:
        raise ValueError("empty projection with nonzero radius")
    diff = difference(values, free, layout)
    terms = cross_bounds(diff, unit, prior, parts, coefficient)
    square = (
        Fraction(values @ values, unit**2)
        + radius**2
        + Fraction(2 * (prior @ prior), ATTO**2)
        + 2 * sum(terms)
    )
    mixed = ceil_root(square * ATTO**2 / scale)
    if refine:
        desc = {**desc, "patch_mixed_upper": mixed}
        improved = refine_cross(terms, diff, unit, prior, radius, witness[0])
        square -= 2 * (sum(terms) - sum(improved))
        mixed = ceil_root(square * ATTO**2 / scale)
    hi = min(mixed, desc["upper"])
    if hi < desc["lower"]:
        raise ValueError("inconsistent mixed force bound")
    return {
        **desc,
        "sum_upper": desc["upper"],
        "mixed_upper": mixed,
        "upper": hi,
        "status": "below" if hi < ATTO * LIMIT else desc["status"],
    }
