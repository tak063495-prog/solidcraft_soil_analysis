"""Check the initial zero-slip interval on four fixed C-02 displacement paths."""

import argparse
from collections import Counter
from pathlib import Path

import numpy as np
from contact_travel import (
    HASHES,
    HERE,
    accepted,
    check_layout,
    coefficients,
    digest,
    geometry,
    sources,
    write,
)
from normal_rational import CORNERS, split
from pressure_report import load


def cone(p, limit=8):
    if (
        p.dtype != object
        or p.shape != (2, 3, 15)
        or any(type(x) is not int for x in p.flat)
        or not 0 <= limit <= 8
    ):
        raise ValueError("expected integer Bernstein coefficients")
    for depth in range(limit + 1):
        x, y, z = p.transpose(1, 0, 2)
        margin = 9 * z * z - 4 * (x * x + y * y)
        ok = (z >= 0) & (margin >= 0)
        if ok.all():
            return "inside", depth
        # Only vertices are point values. A control coefficient alone does
        # not prove that the elastic trajectory has left the friction cone.
        if not ok[:, CORNERS].all():
            return "outside", depth
        if depth < limit:
            p = (p[~ok.all(axis=1), None] @ split().transpose(0, 2, 1)).reshape(
                -1, 3, 15
            )
    return "undecided", limit


def run(paths):
    out = {}
    g = geometry()
    for side in HASHES:
        clock, _, u, ids, other, ix, *_ = sources(g, side)
        check_layout(g, ids, other, ix)
        out[side] = {}
        for n, parent in zip(("p8", 4, 5, 6), (None, *paths), strict=True):
            record = (
                HERE / "traction-history.json"
                if parent is None
                else parent / side / "record.json"
            )
            reference = load(HERE / "contact-travel" / f"travel-{n}-9.json")["sides"][
                side
            ]
            if digest(record) != reference["record"]:
                raise ValueError("unexpected trajectory")
            values = u if parent is None else accepted(parent, side, ix, n)["u"]
            levels = Counter()
            first = None
            for i, v in enumerate(values):
                p, _, kind = coefficients(v, ids, other, ix)
                verdict, depth = cone(p)
                if verdict != "inside":
                    first = {
                        "step": i + 1,
                        "status": verdict,
                        "depth": depth,
                        "normal_sign": kind,
                    }
                    break
                levels[str(depth)] += 1
            count = sum(levels.values())
            out[side][str(n)] = {
                "record": digest(record),
                "proved_zero": count,
                "anchors": int(np.count_nonzero((clock[:count, 1] * 64) % 1 == 0)),
                "levels": dict(sorted(levels.items())),
                "first_other": first,
                "relative": None,
            }
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("paths", nargs=3, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = run(args.paths)
    write(result, HERE / "contact-travel" / "stick-prefix.json", args.check)
    print(result["plus"]["6"])
