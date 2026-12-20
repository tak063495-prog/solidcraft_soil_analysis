"""Prepare a signed derivative enclosure for the next force correction."""

import hashlib
import json

import numpy as np
from blocks import HERE, Path, include, sys, tail

# isort: split
sys.path.insert(0, str(HERE.parent / "2026-12-16-convergence"))
from slip_space import chain_to
from tail import DEPTH, c, compliance, d, paired_response, pm


def fingerprint(blocks, ix, step, cells):
    h = hashlib.sha256()
    for array in (blocks, ix, sorted(cells), [step]):
        v = np.ascontiguousarray(array, dtype="<i8")
        h.update(str(v.shape).encode())
        h.update(v.tobytes())
    return h.hexdigest()


def compute(base, side, step):
    g = c.geometry()
    layout = c.sources(g, side)[3:6]
    ix = layout[2]
    hist, head = chain_to(step - 1)
    entry = []
    key, support, _, raw, _, v = c.start(g, side, base, step, hist, layout, entry=entry)
    blocks = entry + raw + [d.controls(v, layout)]
    pairs = paired_response(g, layout, compliance(g, layout)[0])
    masks = pm.grouped_cells(support, DEPTH)[1]
    if len(blocks) != step - d.STEP + 2:
        raise ValueError("missing interval")
    data = dict(
        tail.assemble(blocks, {step: masks}, ix, pairs, terminal=True, include=include)
    )
    C, E, _D, _F = data[step]
    return {
        "step": step,
        "side": side,
        "record": key,
        "prior": head,
        "inputs": fingerprint(blocks, ix, step, support.cells),
        "center": C,
        "radius": E,
    }


if __name__ == "__main__":
    folder, side, index, dest = sys.argv[1:]
    item = compute(Path(folder), side, int(index))
    with Path(dest).open("x", newline="\n") as fp:
        json.dump(item, fp, separators=(",", ":"))
        fp.write("\n")
    print(side, index, item["inputs"])
