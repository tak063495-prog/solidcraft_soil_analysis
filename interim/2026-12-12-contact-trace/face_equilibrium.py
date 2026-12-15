"""Integer residuals and displacement bounds on the elastic P4 stick/open branches."""

import math
from fractions import Fraction

import numpy as np
from normal_rational import CORNERS, basis, dyadic, split

# Certify these rational inequalities, never report the floating inverse itself.
INVERSE = Fraction(1, 200)
DEFECT = Fraction(1, 2**20)
UNIT = 10**18
LIMIT = Fraction(1, 10**10)


def integers(a):
    if a.dtype != np.float64 or not np.isfinite(a).all():
        raise ValueError("finite binary64 input required")
    v, d = dyadic(a.ravel())
    return v.reshape(a.shape), d


def interface(ids, other, ix):
    """Return the paired x,y,z stiffness in the order ids followed by other."""
    if (
        ids.shape != (25,)
        or other.shape != (25,)
        or len(set(np.r_[ids, other])) != 50
        or ix.shape != (2, 15)
        or not np.array_equal(np.unique(ix), np.arange(25))
        or any(len(set(row)) != 15 for row in ix)
    ):
        raise ValueError("wrong node pairs")
    mass, q = basis()[1]
    scalar = np.zeros((25, 25), dtype=object)
    for face in ix:
        scalar[np.ix_(face, face)] += mass
    local = np.kron(scalar, np.diag([200000, 200000, 1000000]).astype(object))
    dofs = (np.r_[ids, other][:, None] * 3 + np.arange(3)).ravel()
    return dofs, np.block([[local, -local], [-local, local]]), q


def product(a, b):
    """Exact sparse by dense product. Both operands contain Python integers."""
    if (
        a.dtype != object
        or b.dtype != object
        or a.ndim != 2
        or b.ndim != 2
        or a.shape[1] != b.shape[0]
    ):
        raise ValueError("expected compatible integer matrices")
    result = np.empty((a.shape[0], b.shape[1]), dtype=object)
    for i, row in enumerate(a):
        indices = np.flatnonzero(row)
        result[i] = row[indices] @ b[indices]
    return result


def certify_inverse(a, d):
    """A=a/d. If ||I-AB||∞ <= e < 1, then ||A^-1||∞ <= ||B||∞/(1-e)."""
    if a.ndim != 2 or a.shape[0] != a.shape[1] or d <= 0:
        raise ValueError("wrong free matrix")
    try:
        candidate = np.linalg.inv(np.asarray(a, dtype=float) / d)
    except np.linalg.LinAlgError as error:
        raise ValueError("singular free matrix") from error
    b, q = integers(candidate)
    residual = product(a, b)
    j = np.diag_indices(len(a))
    residual[j] -= d * q
    defect = Fraction(max(abs(residual).sum(axis=1)), d * q)
    norm = Fraction(max(abs(b).sum(axis=1)), q)
    if defect > DEFECT or norm > INVERSE * (1 - DEFECT):
        raise ValueError("uncertified inverse")
    return INVERSE


def operator(g, ids, other, ix, stick):
    free = np.isnan(g.constraint)
    dofs, local, q = interface(ids, other, ix)
    if (
        g.k.shape != (750, 750)
        or free.shape != (750,)
        or free.sum() != 600
        or not free[dofs].all()
    ):
        raise ValueError("unexpected free dofs")
    a, d = integers(g.k)
    if stick:
        mult = math.lcm(d, q)
        a *= mult // d
        a[np.ix_(dofs, dofs)] += local * (mult // q)
        d = mult
    rows = a[free]
    certify_inverse(rows[:, free], d)
    return rows, d


def residuals(g, op, values, clock):
    """Exact K u + contact + initial - load, including prescribed columns."""
    a, d = op
    free = np.isnan(g.constraint)
    u, h = integers(values)
    k = product(a, u.T).T
    forces, f = integers(np.stack([g.initial, g.load]))
    x, t = integers(np.where(clock[:, 0] == 0, clock[:, 1], 1.0))
    if len(x) != len(values) or min(x) < 0 or max(x) > t:
        raise ValueError("invalid load path")
    unit = math.lcm(d * h, f * t)
    k *= unit // (d * h)
    for row, z in zip(k, x, strict=True):
        delta = z * (forces[1] - forces[0])
        target = t * forces[0] + delta
        scale2 = max((f * t) ** 2, target @ target)
        r = row - delta[free] * (unit // (f * t))
        yield (
            Fraction(r @ r * (f * t) ** 2, unit**2 * scale2),
            math.ceil(Fraction(max(abs(r)) * UNIT, unit) * INVERSE),
        )


def robust(p, den, radius, stick, limit=8):
    """Allow every nodal component to move independently by radius * 1e-18 m."""
    if (
        p.dtype != object
        or p.shape != (2, 3, 15)
        or den <= 0
        or radius < 0
        or not 0 <= limit <= 8
    ):
        raise ValueError("invalid face bound")
    # A jump involves two nodes. Each Bernstein coefficient is a row of
    # the nodal-to-Bernstein matrix. Child coefficients are convex averages.
    root, m = basis()[0]
    weight = 2 * radius * max(abs(root).sum(axis=1)) * den
    fields = p * (UNIT * m)
    for depth in range(limit + 1):
        x, y, z = fields.transpose(1, 0, 2)
        if stick:
            c = z - weight
            ok = (c >= 0) & (
                9 * c * c >= 4 * ((abs(x) + weight) ** 2 + (abs(y) + weight) ** 2)
            )
        else:
            ok = z + weight <= 0
        if ok.all():
            return True
        if not ok[:, CORNERS].all():
            return False
        if depth < limit:
            fields = (
                fields[~ok.all(axis=1), None] @ split().transpose(0, 2, 1)
            ).reshape(-1, 3, 15)
            weight *= 16
    return False
