"""Paired timings for the same Newton solver, with and without the cell mask."""

import argparse
import contextlib
import io
import json
import statistics
import time
from pathlib import Path

import numpy as np
from active_contact import inspect, solve


def measure(side="minus", depth=5):
    runs = []
    reference = None
    for mode in ("active", "all", "all", "active"):
        with contextlib.redirect_stdout(io.StringIO()):
            wall = time.perf_counter()
            cpu = time.process_time()
            data, stats = solve(side, depth, 876, all_cells=mode == "all")
            solve_cpu = time.process_time() - cpu
            solve_time = time.perf_counter() - wall
            audit = time.perf_counter()
            residual = max(inspect(data, side, depth))
            audit_time = time.perf_counter() - audit
        if reference is None:
            reference = data
        diff = float(abs(data - reference).max())
        np.testing.assert_allclose(data, reference, atol=1e-15, rtol=0)
        runs.append(
            {
                "mode": mode,
                "cpu_s": solve_cpu,
                "wall_s": solve_time,
                "check_s": audit_time,
                "visits": int(stats[:, 3].sum()),
                "residual": residual,
                "diff_m": diff,
            }
        )
        print(runs[-1], flush=True)
    means = {}
    for mode in ("active", "all"):
        block = [x for x in runs if x["mode"] == mode]
        means[mode] = {
            k: statistics.mean(x[k] for x in block)
            for k in ("cpu_s", "wall_s", "check_s")
        }
    return {"side": side, "depth": depth, "runs": runs, "mean": means}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--side", default="minus", choices=["minus", "plus"])
    cli.add_argument("--depth", type=int, default=5, choices=(4, 5))
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    data = measure(args.side, args.depth)
    if args.out:
        with args.out.open("x", newline="\n") as fp:
            json.dump(data, fp, indent=2, allow_nan=False)
            fp.write("\n")
    print(data["mean"])
