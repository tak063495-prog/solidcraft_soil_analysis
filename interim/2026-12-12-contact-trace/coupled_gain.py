"""Bind the normal and tangential responses to the same incident load direction."""

from math import isqrt

from jump_bounds import gain


def root(n, d=1):
    """Smallest integer r with r*r >= n/d for nonnegative rational n/d."""
    if type(n) is not int or type(d) is not int or n < 0 or d <= 0:
        raise ValueError("invalid squared gain")
    r = isqrt(n // d)
    return r + int(r * r * d < n)


def leading_twice(a, b, d):
    """Upper integer for twice the largest eigenvalue of [[a,b],[b,d]]."""
    return a + d + root((a - d) ** 2 + 4 * b * b)


def coupled(m, error):
    """For unit v, bound |T v| + 3/2 |Z v|, including entrywise errors."""
    if (
        m.shape != (3, 2)
        or error.shape != (3, 2)
        or any(type(x) is not int for x in m.flat)
        or any(type(x) is not int or x < 0 for x in error.flat)
    ):
        raise ValueError("invalid coupled response")
    old = gain(m, error)
    (x, y), (u, v), (s, t) = m.tolist()
    a, b, d = x * x + u * u, x * y + u * v, y * y + v * v
    # A=T^T T, B=Z^T Z. Select positive integer weights p:q near
    # ||T|| : (3/2)||Z||. Any such weights give an upper bound.
    p = 2 * root(leading_twice(a, b, d), 2)
    q = 3 * root(s * s + t * t)
    if not p or not q:
        return old
    padding = root(sum(k * k for k in error[:2].flat)) + root(
        9 * sum(k * k for k in error[2]), 4
    )
    # (|Tv|+1.5|Zv|)^2 <= (p+q)/(4pq) v^T (4qA + 9pB) v.
    aa, ab, dd = 9 * s * s, 9 * s * t, 9 * t * t
    best = old
    for left, right in ((p, q), (p * 2, q), (p, q * 2)):
        eig = leading_twice(
            4 * right * a + left * aa,
            4 * right * b + left * ab,
            4 * right * d + left * dd,
        )
        best = min(best, root((left + right) * eig, 8 * left * right) + padding)
    return best
