"""Select a deterministic subset of Bernstein patches for a second integration."""

from fractions import Fraction
from math import isqrt


def priority(answers, *, coverage=Fraction(2, 3)):
    """Cover the requested share of local error, per unit of measured work."""
    if not isinstance(coverage, Fraction) or not 0 < coverage <= 1:
        raise ValueError("invalid coverage")
    if any(
        type(n) is not int or n < 1 or type(e) is not int or e < 0
        for n, e, _ in answers
    ):
        raise ValueError("invalid patch summary")
    errors = sum(e for _, e, _ in answers)
    order = sorted(
        range(len(answers)),
        key=lambda i: Fraction(answers[i][1], answers[i][0]),
        reverse=True,
    )
    selected = []
    partial = 0
    for i in order:
        if coverage.denominator * partial >= coverage.numerator * errors:
            break
        selected.append(i)
        partial += answers[i][1]
    # Launch the most expensive subtrees first, breaking ties in tree order.
    return sorted(selected, key=lambda i: (-answers[i][0], i))


def compatible(a, b):
    """Reject incompatible error balls in the sum of vector norms."""
    _, e, one = a
    _, f, two = b
    if (
        one.shape != (2, 15)
        or two.shape != one.shape
        or any(
            data.dtype != object or any(type(t) is not int for t in data.flat)
            for data in (one, two)
        )
    ):
        raise ValueError("invalid moment vectors")
    # Lower bound the distance of the centers without any floating point.
    # This check can only reject, never reduce the certified radius.
    lower = sum(isqrt((x * x + y * y) << 64) for x, y in (one - two).T)
    if lower > (e + f) << 32:
        raise ValueError("disjoint moment enclosures")


def substitute(answers, rerun, audit, *, coverage=Fraction(2, 3)):
    """Replace whole (visits, error, moments) tuples; never mix their parts."""
    if audit != {}:
        raise ValueError("expected a new refinement record")
    indices = priority(answers, coverage=coverage)
    replies = rerun(indices)
    result = list(answers)
    used = []
    for i, new in zip(indices, replies, strict=True):
        n, error, _ = new
        if type(n) is not int or n < 1 or type(error) is not int or error < 0:
            raise ValueError("invalid refined patch")
        compatible(answers[i], new)
        if error < answers[i][1]:
            result[i] = new
            used.append(i)
    audit.update(
        patches=len(answers),
        selected=indices,
        retained=used,
        patch_error=sum(r[1] for r in answers),
        selected_error=sum(answers[i][1] for i in indices),
        refined_error=sum(r[1] for r in result),
        pilot_visits=sum(r[0] for r in answers),
        selected_visits=sum(answers[i][0] for i in indices),
        additional_visits=sum(r[0] for r in replies),
    )
    return result
