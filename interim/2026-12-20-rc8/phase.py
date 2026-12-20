"""Continue the closed shear stage to its prescribed end with full-point audits."""

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc7"))
from active_contact import inspect, require, solve, sp


def run(side, depth, dest, weekly):
    data, stats = solve(side, depth, 1024)
    errors = inspect(data, side, depth)
    c = sp.chain
    g = c.geometry()
    clock, _, values, _, _, ix, *_ = c.sources(g, side)
    key, ref = sp.saved(weekly, side, depth, ix, values, np.isnan(g.constraint))
    require(np.all(clock[828:1024, 0] == 1) and clock[1024, 0] == 2, "different phase")
    gap = np.max(abs(data - ref[828:1024]), axis=1)
    print(
        "verified",
        side,
        depth,
        key,
        len(data),
        max(errors),
        int(stats[:, 3].sum()),
        int(stats[:, 1].sum() * 72 * 4**depth),
        max(gap),
    )
    with dest.open("xb") as fp:
        np.savez_compressed(
            fp,
            u=data,
            stats=stats,
            residual=errors,
            depth=depth,
            side=side,
            source=key,
            gap=gap,
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("depth", type=int, choices=(4, 5))
    cli.add_argument("dest", type=Path)
    cli.add_argument("weekly", type=Path)
    run(**vars(cli.parse_args()))
