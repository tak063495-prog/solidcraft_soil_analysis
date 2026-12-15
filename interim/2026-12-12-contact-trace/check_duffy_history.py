"""Cross-check the bounds using direct P4 interpolation and pointwise material returns."""

import argparse
from pathlib import Path

import numpy as np
from check_radial_grid import shape
from duffy_history_report import FIRST, PREFIX, STEPS, compare_history, require
from duffy_shear import pairs
from slip_history import groups


def project(previous, current, elastic, slip):
    """Integrate each point with its own subdivision count and closed fraction."""
    delta = current - previous
    count = np.maximum(1, np.ceil(np.linalg.norm(delta, axis=-1) * 20000)).astype(int)
    increment = delta / count[..., None]
    for k in range(int(count.max())):
        a = -previous[..., 2] - k * increment[..., 2]
        b = -previous[..., 2] - (k + 1) * increment[..., 2]
        high = np.maximum(a, b)
        f = np.where(
            np.minimum(a, b) >= 0,
            1.0,
            np.maximum(high, 0) / np.maximum(np.abs(a - b), 1e-100),
        )
        trial = elastic + increment[..., :2] * f[..., None]
        r = 1.5 * np.maximum(0, b)
        length = np.linalg.norm(trial, axis=-1)
        limited = trial * np.minimum(1, r / np.maximum(length, 1e-100))[..., None]
        active = (k < count)[..., None]
        slip += np.where(active, trial - limited, 0.0)
        elastic[:] = np.where(active, limited, elastic)


def compare_points(args, grid, rows, stop):
    g, clock, ids, other, ix, u, v, folders, side = args
    anchors = groups(clock)["anchors"]
    stored = []
    for base in folders:
        with np.load(base / side / "principal.npz", allow_pickle=False) as file:
            stored.append(file["slip"][:, :, :2])
    expected = dict(zip(anchors, np.stack(stored, axis=2), strict=True))
    idx = np.arange(grid**2)
    xy = (np.column_stack((idx % grid, idx // grid)) + 0.5) / grid
    basis = shape(np.vstack([g.positions[:, :2], xy]), ix)
    old = np.zeros((len(basis), 2, 3))
    elastic = np.zeros_like(old[:, :, :2])
    slip = np.zeros_like(elastic)
    peak = np.zeros(2)
    for i, (left, right) in enumerate(zip(u, v, strict=True), 1):
        if i % 16 == 1 and stop.exists():
            raise InterruptedError("stop before next grid block")
        x = np.stack([left, right]).reshape(2, -1, 3)
        jump = (x[:, ids] - x[:, other]).transpose(1, 0, 2).reshape(25, 6)
        current = (basis @ jump).reshape(len(basis), 2, 3)
        project(old, current, elastic, slip)
        old = current
        if i - 1 in expected:
            np.testing.assert_allclose(
                slip[:72], expected.pop(i - 1), rtol=0, atol=1e-14
            )
        if i <= PREFIX:
            require(not slip.any(), "nonzero initial slip")
            continue
        diff = slip[72:, 0] - slip[72:, 1]
        ref = slip[72:, 1]
        value = 1e9 * np.array(
            [
                np.linalg.norm(diff) / np.linalg.norm(ref),
                np.linalg.norm(diff.sum(0)) / np.linalg.norm(ref.sum(0)),
            ]
        )
        step, *bounds = rows[i - FIRST]
        require(
            step == i
            and all(lo <= v <= hi for (lo, hi), v in zip(bounds, value, strict=True)),
            f"grid outside interval at {side} {i}: {value} {bounds}",
        )
        peak = np.maximum(peak, value)
    require(not expected and len(rows) == STEPS - PREFIX, "missing cross-checks")
    return peak


def check(four, five, six, work, grid):
    _, series = compare_history()
    stop = work / "stop"
    for side, n, args in pairs(four, five, six, stop):
        peak = compare_points(args, grid, series[side][f"d{n}"], stop)
        print(
            side,
            n,
            grid,
            "x",
            grid,
            STEPS,
            "steps, peak ppb",
            np.rint(peak).astype(int),
            flush=True,
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("four", "five", "six", "work"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--grid", type=int, choices=(32, 64, 128, 256), default=64)
    check(**vars(cli.parse_args()))
