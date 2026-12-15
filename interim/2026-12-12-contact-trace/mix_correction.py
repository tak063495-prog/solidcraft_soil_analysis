"""Bounded Anderson(1) proposals in the integer displacement coordinates.

The extrapolation only selects trial displacements. It never changes an
integration interval, the inherited history or the independent enclosure.
"""

from fractions import Fraction


class Mixer:
    def __init__(self, limit):
        if type(limit) is not int or limit <= 0:
            raise ValueError("invalid correction limit")
        self.limit = limit
        self.previous = None
        self.weights = []
        self.depth = None

    def propose(self, ticks, delta, *, depth=0):
        if type(depth) is not int or depth < 0:
            raise ValueError("invalid integration depth")
        if (
            not ticks
            or len(ticks) != len(delta)
            or any(type(t) is not int for row in (ticks, delta) for t in row)
        ):
            raise ValueError("invalid fixed-point update")
        if self.previous is not None and len(ticks) != len(self.previous[0]):
            raise ValueError("changed number of free components")
        proposal = [a + b for a, b in zip(ticks, delta, strict=True)]
        if any(abs(t) > self.limit for t in proposal):
            raise ValueError("outside correction limit")
        value = proposal
        weight = Fraction(0)
        if self.previous is not None and self.depth == depth:
            old, last = self.previous
            diff = [a - b for a, b in zip(old, delta, strict=True)]
            den = sum(d * d for d in diff)
            num = sum(d * x for d, x in zip(diff, delta, strict=True))
            if den and num > 0:
                weight = Fraction(min(num, den), den)
                trial = [
                    x + round(weight * (x - y))
                    for x, y in zip(proposal, last, strict=True)
                ]
                if all(abs(t) <= self.limit for t in trial):
                    value = trial
                else:
                    weight = Fraction(0)
        # Keep the two plain fixed-point images, never the extrapolate.
        self.previous = tuple(delta), tuple(proposal)
        self.depth = depth
        self.weights.append([weight.numerator, weight.denominator])
        return value
