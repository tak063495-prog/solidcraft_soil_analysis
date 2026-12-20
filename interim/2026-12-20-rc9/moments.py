"""Compute the next patch moments before the previous force enclosure is assembled.

The replay in endpoint.py checks the complete displacement fingerprint.
No force is accepted from this preparatory calculation alone.
"""

import argparse
import sys
import time
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc8"))
from recenter import c, chain_to, controls, require

# isort: split
from endpoint import candidate_field, extended_kernel, record


def quantize(reference, field, free):
    require(field.shape == reference.shape == (750,) and np.isfinite(field).all())
    np.testing.assert_array_equal(reference[~free], field[~free])
    ticks = [
        round((Fraction(y) - Fraction(x)) * c.ATTO)
        for x, y in zip(reference[free], field[free], strict=True)
    ]
    y, delta = c.move(reference, free, ticks)
    require(delta < c.BOX and max(abs(y - field)) < 1.0e-18)
    return ticks, y


def shifted(side, reference, free):
    item = c.load(HERE.parent / "2026-12-20-rc8" / f"shift-{side}.json")
    field = reference.copy()
    field[free] = item["field"]
    return quantize(reference, field, free)


def prepare(work, base, surf, side, workers):
    begin = time.monotonic()
    hist, _ = chain_to(876)
    g = c.geometry()
    free = np.isnan(g.constraint)
    _, _, u, ids, other, ix, *_ = c.sources(g, side)
    layout = ids, other, ix
    meta = c.load(c.HERE / "duffy-6" / "comparison.json")["sides"][side]
    _, path, _ = c.records(base, side, 6, meta, ix, u, free)
    blocks = [
        controls(
            c.move(path[j - 1], free, hist[j]["sides"][side]["correction"])[0], layout
        )
        for j in range(830, 877)
    ]
    blocks.append(controls(shifted(side, path[876], free)[1], layout))
    field, _ = candidate_field(surf / f"surface-{side}.npz", 878, side)
    ticks = np.rint((field[free] - path[877, free]) * c.ATTO).astype(np.int64).tolist()
    blocks.append(controls(c.move(path[877], free, ticks)[0], layout))
    dest = work / f"ep878{side}.stop"

    def show(depth, n, rows):
        print(
            side,
            depth,
            len(rows),
            n,
            sum(r[0] for r in rows),
            round(time.monotonic() - begin, 1),
            flush=True,
        )

    with TemporaryDirectory() as tmp:
        exe, executor = extended_kernel.build(Path(tmp))
        require(executor == extended_kernel.EXECUTOR)
        for level in (9, 15):
            flags = {"compare": True, "depth": 5, "witness": []} if level == 15 else {}
            record(
                exe,
                blocks,
                level,
                level + 5,
                dest=dest,
                indices=ix,
                gram=True,
                workers=workers,
                extended=True,
                stop=dest,
                progress=show,
                **flags,
            )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("work", "base", "surf"):
        cli.add_argument(k, type=Path)
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("--workers", type=int, default=7)
    prepare(**vars(cli.parse_args()))
