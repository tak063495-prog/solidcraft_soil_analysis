"""Attribute the size of the incoming force *bound* to individual load steps.

Contributions are the projections of the nonnegative 25-component boxes
onto their exact sum, before outward rounding. They sum to one. They are
not estimates of actual physical errors and never alter the certificate.
"""

import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc6"))
from compare_feedback import B, c, chain_to, history_ratio, records, up, verified


def shares(contributions):
    box = np.array(contributions, dtype=object)
    if (
        box.ndim != 2
        or box.shape[1] != 25
        or any(type(x) is not int or x < 0 for x in box.flat)
    ):
        raise ValueError("invalid component")
    total = box.sum(axis=0)
    norm = total @ total
    if norm <= 0:
        raise ValueError("no history")
    weights = [Fraction(x, norm) for x in box @ total]
    if sum(weights) != 1:
        raise ValueError("incomplete attribution")
    return total, weights


def analyze(step):
    if step < 876:
        raise ValueError("requires signed responses from 846")
    source, _, prior, _, _ = records(step)
    incoming = verified(json.loads(source.read_bytes()), step)
    hist, head = chain_to(step - 1)
    if head != prior:
        raise ValueError("different prefix")
    f, q = c.integers(c.geometry().load)
    scale = Fraction(f @ f, q * q)
    result = {}
    for side, info in incoming.items():
        terms = {z["step"]: z["scaled"] for z in info["feedback"]["terms"]}
        factors = info["factors_ppb"]
        boxes = []
        prev = np.zeros(25, object)
        for j, rate in enumerate([max(factors[:2]), *factors[2:]], 831):
            current = np.array(hist[j]["sides"][side]["outgoing"], object)
            boxes.append(terms[j] if j >= 846 else ((current - prev) * rate).tolist())
            prev = current
        total, w = shares(boxes)
        force = up(total, B)
        if (
            len(boxes) != step - 831
            or force.tolist() != info["incoming"]
            or history_ratio(force, scale) != info["history_upper"]
        ):
            raise ValueError("different incoming force")
        result[side] = {
            "upper": info["history_upper"],
            "parts": dict(enumerate(w, 831)),
        }
    return result


if __name__ == "__main__":
    for side, row in analyze(877).items():
        print(side, row["upper"])
        for j, value in sorted(row["parts"].items(), key=lambda x: -x[1]):
            print(j, f"{float(value):.6%}")
