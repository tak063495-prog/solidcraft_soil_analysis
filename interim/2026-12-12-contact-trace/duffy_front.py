"""Reconstruct paired tangential forces per depth-five region on one fixed trajectory."""

import argparse
import subprocess
from pathlib import Path

import numpy as np
from duffy_pair import DRIVER as PAIR
from pressure_report import HASHES, HERE, digest, load, write
from tangent_path import SOLVER, STEPS

DRIVER = HERE / "duffy_front.rs.inc"
REGIONS = 2048
SHAPE = (REGIONS, STEPS)
DETAIL = np.dtype([("counts", "u1", 4), ("norm", "<f8"), ("dot", "<f8")])


def kernel():
    import hashlib

    code, _ = SOLVER.read_bytes().split(b"fn main() {")
    old = hashlib.sha256(code + PAIR.read_bytes()).hexdigest()
    return old, code + DRIVER.read_bytes()


def inputs(folder, side):
    record = HERE / f"duffy-pair-{side}.json"
    meta = load(record)
    if side != meta["side"] or kernel()[0] != meta["source"]:
        raise ValueError("different path or replay")
    expected = {"jump-5.bin": meta["jumps"]["5"]}
    for depth in ("5", "6"):
        grid = meta["grids"][depth]
        expected[depth + "/grid.bin"] = grid["rule"]["sha256"]
        expected[depth + "/right.bin"] = grid["results"]["right"]
    if any(digest(folder / p) != sha for p, sha in expected.items()):
        raise ValueError("changed history, grid or reference")
    return digest(record)


def details(folder):
    path = folder / "front.bin"
    if path.stat().st_size != REGIONS * STEPS * DETAIL.itemsize:
        raise ValueError("partial cell replay")
    return np.memmap(path, mode="r", dtype=DETAIL, shape=SHAPE)


def verify(source, folder):
    data = details(folder)
    norm, dot = data["norm"], data["dot"]
    if not (np.isfinite(norm).all() and np.isfinite(dot).all() and np.min(norm) >= 0):
        raise ValueError("invalid local force")
    totals = np.fromfile(folder / "totals.bin", dtype="<f8").reshape(STEPS, 2, 57)
    if not np.isfinite(totals).all():
        raise ValueError("nonfinite force")
    saved = []
    errors = []
    for i, depth in enumerate(("5", "6")):
        target = np.fromfile(source / depth / "right.bin", dtype="<f8").reshape(
            STEPS, 57
        )
        saved.append(target)
        np.testing.assert_array_equal(totals[:, i, 53:], target[:, 53:])
        count = data["counts"][:, :, 2 * i : 2 * i + 2]
        if np.max(count.sum(axis=2)) > 36 * 4**i:
            raise ValueError("impossible cell counts")
        np.testing.assert_array_equal(count.sum(axis=0), target[:, [53, 55]])
        errors.append(np.max(np.abs(totals[:, i, :53] - target[:, :53]), axis=0))
    delta = saved[1][:, :50] - saved[0][:, :50]
    length = np.linalg.norm(delta, axis=1)
    residual = np.abs(dot.sum(axis=0) - length**2)
    error = float(np.max(np.abs((totals[:, 1, :50] - totals[:, 0, :50]) - delta)))
    if max(np.max(errors), error) > 2e-10 or np.any(residual > length * 2e-10 + 1e-29):
        raise ValueError(f"grouped force mismatch {np.max(errors)} / {error}")
    if np.any(np.abs(dot) > norm * length[None, :] * (1 + 1e-12) + 1e-32):
        raise ValueError("invalid projection")
    return {
        "maxima": [a.tolist() for a in errors],
        "max_delta_error_kn": error,
        "max_projection_error_kn2": float(residual.max()),
        "sha256": {p: digest(folder / p) for p in ("front.bin", "totals.bin")},
    }


def run(parent, output, side, check):
    source = parent / side
    folder = output / side
    record = inputs(source, side)
    program = folder / "front.rs"
    exe = (folder / "front.exe").resolve()
    stop = output / "stop"
    if not check:
        if stop.exists():
            raise InterruptedError("stopped before build")
        folder.mkdir(parents=True, exist_ok=False)
        with program.open("xb") as f:
            f.write(kernel()[1])
        subprocess.run(
            ["rustc", "--edition=2024", "-O", program, "-o", exe], check=True
        )
        subprocess.run([exe, source, folder, stop], check=True)
    if program.read_bytes() != kernel()[1] or inputs(source, side) != record:
        raise ValueError("changed program or inputs")
    result = verify(source, folder)
    result.update(side=side, inputs=record, source=digest(program), binary=digest(exe))
    write(result, folder / "audit.json", check)
    print(side, result["max_delta_error_kn"], result["max_projection_error_kn2"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("side", choices=HASHES)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    run(args.parent, args.output, args.side, args.check)
