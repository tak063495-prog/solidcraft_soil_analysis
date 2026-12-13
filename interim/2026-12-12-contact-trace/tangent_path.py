"""Replay the complete pressure-balanced paths with independent shear quadratures."""

import argparse
import subprocess
from pathlib import Path

import numpy as np
from pressure_difference import history
from pressure_report import HASHES, HERE, TOL, arrays, digest, load, write
from shear_replay import fine, geometry, trace
from traction_replay import WIDTH, balance_inputs
from traction_rule import grid_rule

SIZES = {"active": 42560, **{f"d{d}": 72 * 4**d for d in range(3, 7)}}
SOLVER = HERE / "tangent_path.rs"
STEPS = 4156


def binary(path, data, check):
    value = np.asarray(data, dtype="<f8")
    if not np.isfinite(value).all():
        raise ValueError("nonfinite input")
    if check:
        if path.stat().st_size != value.nbytes:
            raise ValueError("invalid input length")
        np.testing.assert_array_equal(np.fromfile(path, dtype="<f8"), value.ravel())
    else:
        with path.open("xb") as f:
            value.tofile(f)
    return digest(path)


def fields(output, n, steps=STEPS):
    if output.stat().st_size != 8 * 57 * steps:
        raise ValueError("incomplete response")
    raw = np.fromfile(output, dtype="<f8").reshape(steps, 57)
    counts = raw[:, 53:]
    if not (
        np.isfinite(raw).all()
        and np.min(raw[:, 52]) >= 0.0
        and (np.floor(counts) == counts).all()
        and np.min(counts) >= 0
        and np.all(counts[:, :3].sum(axis=1) == n)
        and np.all(counts[:, 3] >= n)
    ):
        raise ValueError("invalid contact counts")
    return (
        raw[:, :50].reshape(steps, 25, 2),
        raw[:, 50:52],
        raw[:, 52],
        counts.astype(np.int64),
    )


def tangential(force, before, scale):
    if (
        force.shape != (len(scale), 25, 2)
        or before.shape != (len(scale), 2, 25, 3)
        or not np.all(scale >= 1)
    ):
        raise ValueError("unexpected seam or load scale")
    plus = before[:, 0, :, :2] + force
    minus = before[:, 1, :, :2] - force
    return np.sqrt(np.sum(plus**2 + minus**2, axis=(1, 2))) / scale


def baseline(folder, side, signed, counts, r):
    data = HERE / "balance-9" / side
    meta = load(data / "audit.json")
    replay = arrays(data / "replay.npz", meta["replay"])
    steps = np.load(data / "steps.npz", allow_pickle=False)["steps"]
    expected = np.vstack(
        [
            np.load(folder / side / block["file"], allow_pickle=False)["signed"]
            for block in load(data / "record.json")["blocks"]
        ]
    )
    np.testing.assert_array_equal(steps[:, 4], counts[:, 3])
    grouped = np.add.reduceat(
        counts[:, :3], [0, 512, 1024, 1536, 2048, 3072, 3644], axis=0
    )
    np.testing.assert_array_equal(grouped, replay["counts"])
    np.testing.assert_allclose(signed, expected, atol=1e-13, rtol=0)
    if not np.all(r < TOL) or np.max(r - replay["checks"][:, 0]) > 2e-12:
        raise ValueError("reference tangential equilibrium not reproduced")


def analyze(g, folders, solved, side, parent, rule, exe, check):
    root = parent / side / rule
    if not check:
        root.mkdir(parents=True, exist_ok=False)
    clock, _, ids, other, ix, shape, w, _, _ = fine(g, side, folders)
    if not (np.all(clock[:, 2] == WIDTH) and WIDTH == 5e-5):
        raise ValueError("partition width changed")
    u, _, _ = history(solved, side, 9)
    jumps = trace(u, ids, other)
    if rule != "active":
        shape, w = grid_rule(int(rule[1]), ix)
    if (
        shape.shape != (SIZES[rule], 25)
        or not np.all(w > 0)
        or abs(float(w.sum()) - 1) > 1e-13
    ):
        raise ValueError("wrong quadrature")
    np.testing.assert_allclose(shape.sum(axis=1), 1.0, rtol=0, atol=5e-14)
    path = root / "jumps.bin"
    grid = root / "grid.bin"
    out = root / "out.bin"
    record = {
        "side": side,
        "rule": rule,
        "points": len(shape),
        "increments": len(clock),
        "record": digest(solved / side / "record.json"),
        "jumps": binary(path, jumps, check),
        "grid": binary(grid, np.column_stack([w, shape]), check),
        "source": digest(SOLVER),
        "program": digest(exe),
    }
    if not check:
        subprocess.run([exe, path, grid, out, parent / "stop"], check=True)
    if any(
        digest(p) != record[name]
        for p, name in [
            (SOLVER, "source"),
            (exe, "program"),
            (path, "jumps"),
            (grid, "grid"),
        ]
    ):
        raise ValueError("changed source or input")
    force, signed, _, counts = fields(out, len(shape))
    before, _, scale = balance_inputs(g, clock, u, ids, other)
    r = tangential(force, before, scale)
    if rule == "active":
        baseline(solved, side, signed, counts, r)
    record.update(
        output=digest(out),
        max_tangent_ratio=float(r.max()),
        max_step=int(r.argmax()) + 1,
        over=int(np.sum(r >= TOL)),
    )
    write(record, root / "audit.json", check)
    print(side, rule, record["max_tangent_ratio"], record["over"], flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("first", "second", "solved", "output", "exe"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--rules", nargs="+", choices=SIZES, default=list(SIZES))
    cli.add_argument("--sides", nargs="+", choices=HASHES, default=list(HASHES))
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    g = geometry()
    for rule in args.rules:
        for side in args.sides:
            if not args.check and (args.output / "stop").exists():
                raise InterruptedError("stop requested before next path")
            analyze(
                g,
                (args.first, args.second),
                args.solved,
                side,
                args.output,
                rule,
                args.exe.resolve(strict=True),
                args.check,
            )
