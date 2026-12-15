"""Bound d4 and d5 against d6 from rest through the final hold, including opening."""

import argparse
import hashlib
from pathlib import Path

from duffy_shear import (
    DEPTHS,
    HASHES,
    PREFIX,
    REF,
    ROOT,
    U,
    pairs,
    provenance,
    require,
    write,
)
from slip_history import coefficients, difference_rows, groups, probes

DEPTH = 6
STEPS = 4156
COLUMNS = (
    "quadrature,side,step,stage,anchor,field_square_sum,norm_sum,uncertain_counts_cells"
)
OUT = ROOT / "duffy-history.json"


def metadata():
    return {
        "depth": DEPTH,
        "cells": 2 * 4**DEPTH,
        "units_per_metre": U,
        "reference": REF,
        "steps": STEPS,
        "probes_per_pair": 448 * 72,
        "paths": {
            side: {str(n): provenance(side, n) for n in (*DEPTHS, REF)}
            for side in HASHES
        },
    }


def history(args, stop):
    g, clock, ids, other, ix, u, v, folders, side = args
    anchors = groups(clock)["anchors"]
    probe, pending = probes(g, side, DEPTH, anchors, folders)

    def convert(path):
        for row in path:
            yield coefficients(row, ids, other, ix)

    result = difference_rows(convert(u), convert(v), DEPTH, stop, probe)
    require(
        not pending
        and len(result) == STEPS
        and all(r == (0, 0, 0) for r in result[:PREFIX]),
        "incomplete history checks",
    )
    sampled = set(anchors)
    return [
        (i + 1, int(clock[i, 0]), int(i in sampled), *r) for i, r in enumerate(result)
    ]


def run(four, five, six, work, output, check):
    path = output.with_suffix(".csv")
    require(
        output.suffix == ".json" and (check or not (output.exists() or path.exists())),
        "invalid output",
    )
    stop = work / "stop"
    lines = [COLUMNS]
    result = metadata()
    for side, n, args in pairs(four, five, six, stop):
        rows = history(args, stop)
        lines.extend(",".join(map(str, (n, side, *r))) for r in rows)
        print(
            side, n, len(rows), "uncertain counts", sum(r[-1] for r in rows), flush=True
        )
    raw = ("\n".join(lines) + "\n").encode()
    result["csv"] = hashlib.sha256(raw).hexdigest()
    if check:
        require(path.read_bytes() == raw, "changed history")
    else:
        with path.open("xb") as file:
            file.write(raw)
    write(result, output, check)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("four", "five", "six", "work"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--output", type=Path, default=OUT)
    cli.add_argument("--check", action="store_true")
    run(**vars(cli.parse_args()))
