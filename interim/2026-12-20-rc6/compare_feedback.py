"""Reassemble the former 861+ and new 846+ response bounds for the SAME step."""

import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [
    str(HERE.parent / "2026-12-12-contact-trace"),
    str(HERE.parent / "2026-12-16-convergence"),
]
import chain_balance as c
from chain_bounds import history_ratio, up
from feedback_857 import records, verified
from refine_856 import B
from slip_space import chain_to


def compare():
    path, _, prior, _, _ = records(876)
    pre = json.loads(path.read_bytes())
    data = verified(pre, 876)
    hist, head = chain_to(875)
    if head != prior:
        raise ValueError("different verified prefix")
    f, q = c.integers(c.geometry().load)
    scale = Fraction(f @ f, q * q)
    results = {}
    for side, info in data.items():
        terms = {t["step"]: t for t in info["feedback"]["terms"]}
        weights = info["factors_ppb"]
        previous = np.zeros(25, object)
        total = np.zeros((2, 25), object)
        for j, rate in enumerate([max(weights[:2]), *weights[2:]], 831):
            current = np.array(hist[j]["sides"][side]["outgoing"], object)
            if j < 846:
                total += (current - previous) * rate
            else:
                term = terms[j]
                new = term["scaled"]
                old = term["previous_scaled"] if j < 861 else new
                total[0] += old
                total[1] += new
            previous = current
        old, new = (up(row, B) for row in total)
        if (
            np.any(new > old)
            or new.tolist() != info["incoming"]
            or history_ratio(new, scale) != info["history_upper"]
        ):
            raise ValueError("different transport sum")
        results[side] = [history_ratio(old, scale), info["history_upper"]]
    return results


if __name__ == "__main__":
    print(compare())
