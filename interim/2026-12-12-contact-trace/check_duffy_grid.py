"""Replay both pairs on a separate midpoint grid. This is a cross-check only."""

import argparse
from pathlib import Path

from check_radial_grid import evaluate_pair
from duffy_shear import pairs
from duffy_shear_report import assess


def check(four, five, six, work, grid):
    _, series = assess()
    stop = work / "stop"
    for side, n, args in pairs(four, five, six, stop):
        rows = [
            [i, *[[None, *interval] for interval in bounds]]
            for i, *bounds in series[side][f"d{n}"]
        ]
        print(f"d{n}", end=" ", flush=True)
        evaluate_pair(*args, grid, rows, stop)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("four", "five", "six", "work"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--grid", type=int, choices=(256, 512, 1024), default=512)
    check(**vars(cli.parse_args()))
