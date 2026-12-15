"""Compare two exact Rust kernels on shallow integration of the original 856 histories."""

import argparse
import hashlib
import time
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from chain_balance import (
    HERE,
    STEP,
    build,
    check_layout,
    controls,
    digest,
    geometry,
    load,
    output,
    records,
    sources,
)
from fast_chain import REFERENCE, build_fast
from slip_chain import integrate
from verify_selective import ANCHOR

TARGET = 856


def histories(parent):
    if digest(output(851)) != ANCHOR:
        raise ValueError("wrong anchor")
    anchor = load(output(851))
    g = geometry()
    free = np.isnan(g.constraint)
    for side in ("plus", "minus"):
        _, _, u, ids, other, ix, *_ = sources(g, side)
        check_layout(g, ids, other, ix)
        meta = load(HERE / "duffy-6" / "comparison.json")["sides"][side]
        record, path, _ = records(parent, side, 6, meta, ix, u, free)
        if record != anchor["sides"][side]["record"]:
            raise ValueError("different d6 path")
        history = [controls(v, (ids, other, ix)) for v in path[STEP - 1 : TARGET]]
        if len(history) != 27:
            raise ValueError("incomplete history")
        yield side, history


def compare(parent, stop):
    if stop.exists():
        raise InterruptedError("stopped before kernel comparison")
    with TemporaryDirectory(dir=stop.parent) as tmp:
        root = Path(tmp)
        fast = root / "specialized"
        fast.mkdir()
        reference, source = build(root, angular=True)
        other, kernel = build_fast(fast)
        if source != REFERENCE:
            raise ValueError("unexpected source")
        print("reference", source, "specialized", kernel, flush=True)
        for side, history in histories(parent):
            for d in (8, 9):
                pair = (reference, other) if side == "plus" else (other, reference)
                times = {}
                rows = None
                for exe in pair:
                    if stop.exists():
                        raise InterruptedError("stopped before next integral")
                    start = time.perf_counter()
                    reply = integrate(exe, history, d, d + 5)
                    times[exe] = time.perf_counter() - start
                    result = [(n, e, v.tolist()) for n, e, v in reply]
                    if rows is not None and result != rows:
                        raise ValueError("unequal integration")
                    rows = result
                print(
                    side,
                    d,
                    sum(r[0] for r in rows),
                    hashlib.sha256(repr(rows).encode()).hexdigest(),
                    round(times[reference], 4),
                    round(times[other], 4),
                    flush=True,
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("--stop", type=Path, required=True)
    args = parser.parse_args()
    compare(args.parent, args.stop)
