"""Cross-check the same corrected C-02 endpoint with angular error control."""

import argparse
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from chain_balance import (
    ATTO,
    HASHES,
    HERE,
    REFINED,
    STEP,
    check_layout,
    describe,
    digest,
    geometry,
    integers,
    load,
    move,
    output,
    overlap,
    predecessors,
    records,
    sources,
    write,
)
from direction_balance import DIRECTION
from first_slip import sticking
from slip_chain import build, controls, integrate, residual

END = 836
PIN = "0b8cb42df6ab693be381dbc0e5173fe386518e522ae3f442b7b1b9cca9d08ff5"
OUT = HERE / "contact-travel" / "angular-836.json"


def run(parent, stop):
    if digest(output(END)) != PIN:
        raise ValueError("unexpected corrected endpoint")
    checked = load(output(END))
    if checked["direction"] != DIRECTION or checked["step"] != END:
        raise ValueError("incorrect history")
    prev, _ = predecessors(END + 1, checked["source"])
    prev[STEP] = load(REFINED)
    g = geometry()
    k = integers(g.k)
    free = np.isnan(g.constraint)
    with TemporaryDirectory() as folder:
        exe, code = build(Path(folder), angular=True)
        data = {"step": END, "reference": PIN, "source": code, "sides": {}}
        for side in HASHES:
            _, _, u, ids, other, ix, *_ = sources(g, side)
            layout = ids, other, ix
            check_layout(g, *layout)
            meta = load(HERE / "duffy-6" / "comparison.json")["sides"][side]
            record, path, _ = records(parent, side, 6, meta, ix, u, free)
            row = checked["sides"][side]
            if row["record"] != record:
                raise ValueError("different displacement archive")
            blocks = []
            for j in range(STEP, END + 1):
                item = prev[j]["sides"][side]
                v, movement = move(path[j - 1], free, item["correction"])
                if math.ceil(movement * ATTO) != item["change_upper"]:
                    raise ValueError("wrong correction")
                blocks.append(controls(v, layout))
            base = sticking(g, k, layout, v)
            reports = []
            for depth in (11, 12):
                if stop.exists():
                    raise InterruptedError("stopped before integral")
                rows = integrate(exe, blocks, depth, depth + 5)
                values = residual(g, base, rows, layout, depth + 5)
                desc = describe(values, np.array(row["incoming"], object))
                desc.update(depth=depth, last=depth + 5, visits=sum(x[0] for x in rows))
                for other_desc in [row["after"], *reports]:
                    overlap(desc, other_desc)
                reports.append(desc)
                print(side, desc, flush=True)
            data["sides"][side] = reports
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("--stop", type=Path, required=True)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    if OUT.exists() and not args.check:
        cli.error("use --check to verify previous results")
    write(run(args.parent, args.stop), OUT, args.check)
