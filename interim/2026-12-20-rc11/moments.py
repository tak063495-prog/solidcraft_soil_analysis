"""Integrate the exact corrected history and a new integer endpoint."""

import argparse
import sys
import time
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc8"))
from recenter import c, chain_to, controls, require

# isort: split
from endpoint import candidate_field, extended_kernel, record


def displacement_path(base, side, degree, meta, ix, u, free):
    """Accept the pinned d6 export or the original audited block records."""
    require(degree == 6)
    if not (base / f"reference-{side}.npz").exists():
        return c.records(base, side, degree, meta, ix, u, free)
    home = str(HERE.parent / "2026-12-20-rc10")
    if home not in sys.path:
        sys.path.insert(0, home)
    from reference_fields import saved

    key, path = saved(base, side, ix, u, free)
    return key, path, None


def provisional(surf, side, step, v, free):
    """Share the rounding order between integration and endpoint replay."""
    field, key = candidate_field(surf / f"surface-{side}.npz", step, side)
    ticks = np.rint((field[free] - v[free]) * c.ATTO).astype(np.int64).tolist()
    return c.move(v, free, ticks)[0], key


def prepare(work, base, surf, side, workers, step, depth, *, coarse_only=False):
    begin = time.monotonic()
    hist, _ = chain_to(step - 1)
    g = c.geometry()
    free = np.isnan(g.constraint)
    _, _, u, ids, other, ix, *_ = c.sources(g, side)
    layout = ids, other, ix
    meta = c.load(c.HERE / "duffy-6" / "comparison.json")["sides"][side]
    _, path, _ = displacement_path(base, side, 6, meta, ix, u, free)
    blocks = [
        controls(
            c.move(path[j - 1], free, hist[j]["sides"][side]["correction"])[0], layout
        )
        for j in range(830, step)
    ]
    u, _ = provisional(surf, side, step, path[step - 1], free)
    blocks.append(controls(u, layout))
    dest = work / f"ep{step}{side}.stop"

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
        levels = (9,) if coarse_only else (9, depth)
        for level in levels:
            flags = (
                {"compare": True, "depth": 5, "witness": []} if level == depth else {}
            )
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
    cli.add_argument("--step", type=int, choices=(881, 882, 883, 884), default=881)
    cli.add_argument("--depth", type=int, choices=(14, 15), default=14)
    prepare(**vars(cli.parse_args()))
