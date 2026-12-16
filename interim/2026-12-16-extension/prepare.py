"""Integrate a fixed corrected field independently of the incoming error estimate."""

import sys
import time
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-accuracy"))
from endpoint import c, candidate_field, chain_to, controls, extended_kernel
from patch_dump import archive_depth, record


def prepare(base, fields, side, step):
    g = c.geometry()
    layout = c.sources(g, side)[3:6]
    history, _ = chain_to(step - 1)
    _, _, _, _, prior, v = c.start(g, side, base, step, history, layout)
    u, _ = candidate_field(fields / f"surface-{side}.npz", step, side)
    free = np.isnan(g.constraint)
    ticks = np.rint((u[free] - v[free]) * c.ATTO).astype(np.int64).tolist()
    val, _ = c.move(v, free, ticks)
    if max(abs(val - u)) >= 1.0e-18:
        raise ValueError("candidate drift")
    return prior + [controls(val, layout)], layout[2]


def run(base, fields, dest, side, step):
    start = time.monotonic()

    def progress(level, n, rows):
        print(
            side,
            level,
            len(rows),
            n,
            sum(r[0] for r in rows),
            round(time.monotonic() - start, 1),
            flush=True,
        )

    blocks, ids = prepare(base, fields, side, step)
    with TemporaryDirectory() as folder:
        exe, _ = extended_kernel.build(Path(folder))
        for level, options in [
            (9, {}),
            (archive_depth(step), {"compare": True, "depth": 5, "witness": []}),
        ]:
            record(
                exe,
                blocks,
                level,
                level + 5,
                dest=dest,
                indices=ids,
                gram=True,
                workers=7,
                stop=dest,
                progress=progress,
                extended=True,
                **options,
            )


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:4]), sys.argv[4], int(sys.argv[5]))
