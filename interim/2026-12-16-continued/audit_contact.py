"""Check the fixed integer correction independently of the integration run."""

import argparse
import json
import math
import runpy
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-accuracy"))
from endpoint import c, candidate_field, chain_to
from join_endpoint import join

# The legacy contact directory also contains a module called slip_report.
gather = runpy.run_path(str(HERE.parent / "2026-12-16-accuracy" / "slip_report.py"))[
    "gather"
]


def exact_ticks(u, v, free):
    if (
        u.shape != v.shape
        or free.shape != v.shape
        or not np.all(np.isfinite(u))
        or not np.all(np.isfinite(v))
    ):
        raise ValueError("invalid field")
    if not np.array_equal(u[~free], v[~free]):
        raise ValueError("changed constraint")
    # Subtract the exact binary inputs and round rational values to nearest, ties to even.
    return [
        round((Fraction(float(x)) - Fraction(float(y))) * c.ATTO)
        for x, y in zip(u[free], v[free], strict=True)
    ]


def check(base, fields, folder, slip_path=HERE / "slip.json", first=860):
    slip = json.loads(slip_path.read_bytes())
    end = slip["last"]
    g = c.geometry()
    free = np.isnan(g.constraint)
    history, head = chain_to(end)
    if (
        head != slip["chain"]
        or gather(folder / f"cert{end}", end, report_failures="failures" in slip)
        != slip
    ):
        raise ValueError("different slip certificates")
    if not 860 <= first <= end:
        raise ValueError("invalid check range")
    for k in range(first, end + 1):
        proof = join(folder, fields, k)
        if proof != history[k]:
            raise ValueError("different endpoint")
        for side, row in proof["sides"].items():
            layout = c.sources(g, side)[3:6]
            key, _, _, _, _, v = c.start(g, side, base, k, history, layout)
            u, _ = candidate_field(fields / f"surface-{side}.npz", k, side)
            ticks = exact_ticks(u, v, free)
            if key != row["record"] or len(ticks) != 600 or ticks != row["correction"]:
                raise ValueError("wrong correction")
            x, movement = c.move(v, free, ticks)
            if (
                math.ceil(movement * c.ATTO) != row["change_upper"]
                or float(np.max(abs(x - u))) != proof["roundoff_m"][side]
            ):
                raise ValueError("incorrect displacement bound")
            print(k, side, len(ticks), row["after"]["upper"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("base", type=Path)
    p.add_argument("fields", type=Path)
    p.add_argument("folder", type=Path)
    p.add_argument("--slip", type=Path, default=HERE / "slip.json")
    p.add_argument("--first", type=int, default=860)
    a = p.parse_args()
    check(a.base, a.fields, a.folder, a.slip, a.first)
