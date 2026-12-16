"""Re-evaluate the previous bound on precisely the same displacement history."""

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-12-contact-trace"))
import chain_balance as c
import direction_bound as d
import sliding_transport as st

sys.path.insert(0, str(HERE.parent / "2026-12-16-convergence"))
from slip_space import chain_to


def compare(base, step, side):
    previous, head = chain_to(step - 1)
    path = c.output(step).with_name(f"transport-{step}.json")
    old = c.load(path)
    if head != old["prior"]:
        raise ValueError("different history")
    g = d.geometry()
    _, _, u, ids, other, ix, *_ = d.sources(g, side)
    layout = ids, other, ix
    key, _, _, raw, _, end = c.start(g, side, base, step, previous, layout)
    meta = d.load(d.HERE / "duffy-6" / "comparison.json")["sides"][side]
    record, fields, _ = d.records(base, side, 6, meta, ix, u, np.isnan(g.constraint))
    blocks = [d.controls(fields[d.STEP - 2], layout), *raw, d.controls(end, layout)]
    a = st.certify(blocks)
    b = st.certify(blocks, local=True)
    item = old["sides"][side]
    if (
        record != key
        or record != item["record"]
        or any(v != item[k] for k, v in a.items())
    ):
        raise ValueError("changed input")
    x, y = a.pop("factors_ppb"), b.pop("factors_ppb")
    if a != b or any(r > s for r, s in zip(y, x, strict=True)):
        raise ValueError("larger bound")
    rows = [previous[j]["sides"][side]["outgoing"] for j in range(d.STEP + 1, step)]
    f, q = d.integers(g.load)
    scale = Fraction(f @ f, q * q)

    def bound(weights):
        return st.history_ratio(st.propagate(rows, weights), scale)

    return {
        "step": step,
        "side": side,
        "prior": head,
        "source": c.digest(path),
        "old": bound(x),
        "tight": bound(y),
        "factors_ppb": y,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("base", type=Path)
    p.add_argument("step", type=int)
    p.add_argument("side", choices=("plus", "minus"))
    p.add_argument("out", type=Path)
    a = p.parse_args()
    r = compare(a.base, a.step, a.side)
    with a.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(r, f, indent=2)
        f.write("\n")
    print(r["old"], r["tight"])
