"""Cross-check the shear bounds using nodal P4 interpolation and elastic replay.

This separate midpoint quadrature is a diagnostic. It never enters a bound.
"""

import argparse
from pathlib import Path

import numpy as np
from normal_rational import POWERS
from radial_integrals import (
    FIRST,
    HASHES,
    HERE,
    P8,
    PARENT,
    PREFIX,
    accepted,
    check_layout,
    digest,
    geometry,
    groups,
    load,
    require,
    sources,
)
from radial_report import compare


def shape(xy, ix):
    """Lagrange basis from its factors, without the Bernstein conversion."""
    x, y = xy.T
    right = x > y
    uvw = np.column_stack((1 - np.maximum(x, y), abs(x - y), np.minimum(x, y)))
    basis = np.ones((len(x), 15))
    for j, alpha in enumerate(POWERS):
        for i, d in enumerate(alpha):
            for k in range(d):
                basis[:, j] *= (4 * uvw[:, i] - k) / (d - k)
    out = np.zeros((len(x), 25))
    out[np.arange(len(x))[:, None], ix[right.astype(int)]] = basis
    np.testing.assert_allclose(out.sum(1), 1, atol=1e-13, rtol=0)
    return out


def replay(basis, jump):
    """Project the elastic traction predictor and retain its plastic excess."""
    old = elastic = None
    slip = np.zeros((len(basis), 2, 2))
    for nodal in jump:
        values = (basis @ nodal).reshape(len(basis), 2, 3)
        t = values[:, :, :2]
        r = -1.5 * values[:, :, 2]
        require(r.min() > 0, "open contact")
        if old is None:
            require(np.all(np.linalg.norm(t, axis=2) <= r), "nonzero initial slip")
            old = values
            elastic = t
            continue
        require(
            np.max(np.linalg.norm(values - old, axis=2)) < 0.00005, "multiple updates"
        )
        trial = elastic + (t - old[:, :, :2])
        norm = np.linalg.norm(trial, axis=2)
        elastic = trial * np.minimum(1, r / np.maximum(norm, 1e-30))[:, :, None]
        slip += trial - elastic
        old = values
        yield slip.copy()


def evaluate(six, side, grid, rows, stop):
    g = geometry()
    clock, _, u, ids, other, ix, *_ = sources(g, side)
    check_layout(g, ids, other, ix)
    require(
        load(PARENT)["sides"][side]["records"]
        == {
            "6": digest(six / side / "record.json"),
            "p8": digest(HERE / "traction-history.json"),
        },
        "unexpected replay",
    )
    v = accepted(six, side, ix, 6)["u"]
    evaluate_pair(
        g, clock, ids, other, ix, u, v, (P8, HERE / "duffy-6"), side, grid, rows, stop
    )


def evaluate_pair(
    g, clock, ids, other, ix, u, reference, folders, side, grid, rows, stop
):
    last = PREFIX + len(rows)
    require(
        [r[0] for r in rows] == list(range(FIRST, last + 1)),
        "incomplete grid comparison",
    )
    nodal = []
    for path in (u, reference):
        xyz = np.asarray(path[PREFIX - 1 : last]).reshape(len(rows) + 1, -1, 3)
        nodal.append(xyz[:, ids] - xyz[:, other])
    jump = np.concatenate(nodal, axis=2)
    anchors = groups(clock)["anchors"]
    for j, base in enumerate(folders):
        with np.load(base / side / "principal.npz", allow_pickle=False) as file:
            stored = dict(zip(anchors, file["slip"], strict=True))
        for i, slip in enumerate(replay(shape(g.positions[:, :2], ix), jump), FIRST):
            if i - 1 in stored:
                np.testing.assert_allclose(
                    slip[:, j], stored[i - 1][:, :2], atol=1e-15, rtol=0
                )
    sq = np.zeros((len(rows), 2))
    vec = np.zeros((len(rows), 2, 2))
    for offset in range(0, grid**2, 8192):
        if stop.exists():
            raise InterruptedError("stop between grid blocks")
        idx = np.arange(offset, min(offset + 8192, grid**2))
        pts = (np.column_stack((idx % grid, idx // grid)) + 0.5) / grid
        for k, slip in enumerate(replay(shape(pts, ix), jump)):
            slip[:, 0] -= slip[:, 1]
            sq[k] += np.einsum("ijk,ijk->j", slip, slip)
            vec[k] += slip.sum(0)
    ratio = np.sqrt(sq[:, 0] / sq[:, 1])
    signed = np.linalg.norm(vec[:, 0], axis=1) / np.linalg.norm(vec[:, 1], axis=1)
    observed = np.column_stack((ratio, signed)) * 1e9
    for (i, *checks), actual in zip(rows, observed, strict=True):
        for (_, lo, hi), v in zip(checks, actual, strict=True):
            if not lo <= v <= hi:
                raise ValueError(f"{side} sample outside bounds at {i}: {lo} {v} {hi}")
    print(
        side,
        grid,
        "x",
        grid,
        len(rows),
        "steps inside both intervals; above threshold",
        (observed > 10**6).sum(0),
        "peak ppb",
        np.rint(observed.max(0)).astype(int),
        flush=True,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("six", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("--grid", type=int, choices=(256, 512, 1024), default=512)
    args = cli.parse_args()
    _, series = compare()
    for side in HASHES:
        evaluate(args.six, side, args.grid, series[side], args.work / "stop")
