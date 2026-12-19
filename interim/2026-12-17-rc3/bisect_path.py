"""Bisect every accepted load increment, starting again from zero stress."""

import argparse
from pathlib import Path

import numpy as np
from cross import Crossing, require


def solve(
    path,
    out,
    mode,
    budget,
    factor=None,
    resume=None,
    partial_guide=False,
    keep=None,
    subdivide=2,
    minimum=65536,
):
    if out.exists() or out.suffix != ".npz" or budget < 1:
        raise ValueError("bad output or work limit")
    require(
        minimum in (65536, 262144, 1048576)
        and subdivide in (2, 3, 4)
        and (keep is None or resume is not None),
        "wrong restart or cutback",
    )
    m = Crossing(4, 2)
    m.iterations = 0
    with np.load(path, allow_pickle=False) as a:
        for key in ("coords", "cells", "free", "load", "ids"):
            np.testing.assert_array_equal(a[key], getattr(m, key))
        f = float(a["factor"]) if factor is None else factor
        require(1 <= f <= 1.35, "bad fixed strength")
        p = a["progress"][:, 0]
        h = a["u"]
    delta = np.diff(p, prepend=0.0)
    require(
        len(p) > 0
        and (p[-1] == 1 or (partial_guide and 0 < p[-1] < 1))
        and 0 < min(delta) <= max(delta) <= 1 / 16
        and len(p) == len(h),
        "invalid source",
    )
    target = list(np.column_stack((p - delta / 2, p)).ravel())
    u = np.zeros_like(m.load)
    s = np.zeros((len(m.w), 4))
    tangent = u
    guide = np.diff(h, axis=0, prepend=u[None, :]) / delta[:, None]
    history = []
    rows = []
    q = 0.0
    if resume is not None:
        with np.load(resume, allow_pickle=False) as prefix:
            size = len(prefix["progress"])
            count = size if keep is None else keep
            require(
                2 <= count <= size and float(prefix["factor"]) == f, "wrong restart"
            )
        rows, history, u, s = m.prefix(resume, count, f)
        q = rows[-1][0]
        require(q <= p[-1], "restart beyond guide")
        seen = {row[0] for row in rows}
        require(all(x in seen for x in target if x <= q), "restart skipped a target")
        target = [x for x in target if x > q]
        tangent = (u - history[-2]) / (q - rows[-2][0])
    while target and m.iterations < budget:
        t = target[0]
        ext = guide[np.searchsorted(p, t)]
        local = tangent if q else ext
        seeds = (ext, local) if mode == "guide" else (local, ext)
        for direction in seeds:
            result = m.newton(direction * (t - q), s, t, f, [0.0], 36)
            if result is not None:
                break
        if result is None:
            print("cut", q, t, m.iterations, flush=True)
            if (t - q) / 2 < 1 / minimum:
                break
            cut = (t - q) / subdivide
            # Keep the selected lower limit on the increment size.
            target.insert(0, q + cut if cut >= 1 / minimum else (q + t) / 2)
            continue
        v, _, j = result
        z = u + v
        gap, _, next_s, _, count, strain = m.evaluate(z - u, s, t, f, False)
        require(gap < 1e-9, "failed total displacement replay")
        tangent = (z - u) / (t - q)
        u, s, q = z, next_s, target.pop(0)
        history.append(z)
        rows.append([q, gap, count, strain, j])
        print("accepted", len(rows), q, gap, m.iterations, flush=True)
    np.savez_compressed(
        out,
        coords=m.coords,
        cells=m.cells,
        free=m.free,
        load=m.load,
        ids=m.ids,
        u=np.array(history).reshape(-1, len(u)),
        stress=s,
        progress=np.array(rows).reshape(-1, 5),
        factor=f,
        diagonal="original",
        midpoints=False,
    )
    if q != 1:
        raise SystemExit("incomplete path")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("path", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--mode", choices=("guide", "local"), default="guide")
    cli.add_argument(
        "--factor",
        type=float,
        help="override the constant strength from the first increment",
    )
    cli.add_argument(
        "--resume", type=Path, help="replay the converged prefix before continuing"
    )
    cli.add_argument(
        "--partial-guide",
        action="store_true",
        help="refine an unfinished prefix and save a restart (still exits incomplete)",
    )
    cli.add_argument(
        "--keep",
        type=int,
        help="reuse just the first N accepted increments of --resume",
    )
    cli.add_argument(
        "--subdivide",
        type=int,
        choices=(2, 3, 4),
        default=2,
        help="shrink a failed increment by this divisor, keeping the mandatory targets",
    )
    cli.add_argument(
        "--minimum",
        type=int,
        choices=(65536, 262144, 1048576),
        default=65536,
        help="denominator of the smallest automatic cutback",
    )
    cli.add_argument("--budget", type=int, default=1300)
    solve(**vars(cli.parse_args()))
