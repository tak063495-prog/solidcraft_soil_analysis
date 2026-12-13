"""Compare three re-equilibrated paths in the same sampled space of slip histories."""

import argparse
import subprocess
from pathlib import Path

import numpy as np
from duffy_front import inputs
from duffy_pair import accepted, distance
from pressure_report import HASHES, HERE, NAMES, TOL, digest, load, peak, write
from shear_replay import trace
from tangent_path import SOLVER, STEPS, binary, fields, tangential
from tangent_report import segment
from traction_replay import balance_inputs, geometry, sources


def build(folder, check):
    prefix, _ = SOLVER.read_bytes().split(b"fn main() {")
    source = folder / "triplet.rs"
    executable = (folder / "triplet.exe").resolve()
    code = prefix + (HERE / "duffy_triplet.rs.inc").read_bytes()
    if not check:
        folder.mkdir(parents=True, exist_ok=False)
        with source.open("xb") as f:
            f.write(code)
        subprocess.run(
            ["rustc", "--edition=2024", "-O", source, "-o", executable], check=True
        )
    if source.read_bytes() != code:
        raise ValueError("different triplet program")
    return executable


def previous(folder, side):
    record = inputs(folder, side)
    meta = load(HERE / f"duffy-pair-{side}.json")
    if digest(folder / "jump-4.bin") != meta["jumps"]["4"]:
        raise ValueError("different coarse path")
    for d, item in meta["grids"].items():
        if digest(folder / d / "difference.bin") != item["results"]["difference"]:
            raise ValueError("changed first two levels")
    return record, meta


def checked(path, points, old, means, squares):
    rows = np.fromfile(path, dtype="<f8")
    if rows.size != 7 * len(means) or not np.isfinite(rows).all():
        raise ValueError("invalid difference array")
    rows = rows.reshape(-1, 7)
    a, b, c, d, maximum, point, back = rows.T
    np.testing.assert_array_equal(a, old)
    if (
        np.any(rows[:, [0, 1, 3, 4, 5, 6]] < 0)
        or np.any(point >= points)
        or np.any(np.floor(point) != point)
        or np.any(back > 1 + 1e-10)
        or np.any(b > maximum * (1 + 1e-10))
        or np.any(abs(c) > np.sqrt(a * b) * (1 + 1e-10))
        or np.any(abs(d - (a + b + 2 * c)) > 1e-10 * (a + b))
        or np.any(np.linalg.norm(means, axis=1) > np.sqrt(b) + 1e-14)
        or np.any(np.sqrt(b) > np.sqrt(squares[0]) + np.sqrt(squares[1]) + 1e-14)
    ):
        raise ValueError("inconsistent slip history")
    return rows


def compare(rows, reference, indices):
    _, b, c, d, maximum, point, back = rows.T
    first, second = np.sqrt(rows[indices, :2].sum(axis=0))
    varied = bool(first > 0 and second > 0)
    i = indices[np.argmax(maximum[indices])]
    return {
        "difference_45": float(first),
        "slip_56": distance(b, reference, indices),
        "slip_46": distance(d, reference, indices),
        "cosine": float(c[indices].sum() / (first * second)) if varied else None,
        "log2_ratio": float(np.log2(first / second)) if varied else None,
        "peak_opposed_fraction": peak(back, indices),
        "peak_sampled_56_m": {
            "step": int(i + 1),
            "point": int(point[i]) if maximum[i] > 0 else None,
            "value": float(np.sqrt(maximum[i])),
        },
    }


def replay(pair, solved, output, side, check):
    src = pair / side
    folder = output / side
    stop = output / "stop"
    if not check and stop.exists():
        raise InterruptedError("stopped before comparison")
    record, meta = previous(src, side)
    g = geometry()
    clock, _, _, ids, other, ix, *_ = sources(g, side)
    history = accepted(solved, side, ix, 6)
    before, _, scale = balance_inputs(g, clock, history["u"], ids, other)
    masks = {
        "all": np.arange(STEPS),
        "anchors": np.flatnonzero((clock[:, 1] * 64) % 1 == 0),
        **{key: np.flatnonzero(clock[:, 0] == j) for j, key in enumerate(NAMES)},
    }
    if len(masks["anchors"]) != 448 or not np.array_equal(
        np.concatenate([masks[k] for k in NAMES]), masks["all"]
    ):
        raise ValueError("different accepted grid")
    exe = build(folder, check)
    path = folder / "jump-6.bin"
    sha = binary(path, trace(history["u"], ids, other), check)
    info = {
        "side": side,
        "pair": record,
        "record": digest(solved / side / "record.json"),
        "source": digest(folder / "triplet.rs"),
        "binary": digest(exe),
        "jump": sha,
        "full_history_relative_upper": None,
        "grids": {},
    }
    for d in ("5", "6"):
        base = src / d
        dst = folder / d
        n = meta["grids"][d]["rule"]["points"]
        if not check:
            dst.mkdir()
            subprocess.run(
                [
                    exe,
                    src / "jump-4.bin",
                    src / "jump-5.bin",
                    path,
                    base / "grid.bin",
                    dst,
                    stop,
                ],
                check=True,
            )
        _, mean5, sq5, _ = fields(base / "right.bin", n)
        force, mean6, sq6, counts = fields(dst / "forces.bin", n)
        old = np.fromfile(base / "difference.bin", dtype="<f8")
        rows = checked(dst / "stats.bin", n, old, mean5 - mean6, (sq5, sq6))
        residual = tangential(force, before, scale)
        if d == "6":
            np.testing.assert_array_equal(counts[:, 3], history["steps"][:, 4])
            np.testing.assert_allclose(mean6, history["signed"], rtol=0, atol=1e-13)
            if not np.all(residual < TOL) or np.any(
                residual > history["steps"][:, 0] + 2e-12
            ):
                raise ValueError("fine solution not reproduced")
        info["grids"][d] = {
            "points": n,
            "files": {p: digest(dst / p) for p in ("forces.bin", "stats.bin")},
            "groups": {
                k: {**compare(rows, sq6, m), "tangent6": segment(residual, m)}
                for k, m in masks.items()
            },
        }
        print(side, d, info["grids"][d]["groups"]["all"], flush=True)
    if previous(src, side)[0] != record:
        raise ValueError("changed comparison inputs")
    write(info, folder / "comparison.json", check)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("pair", "solved", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("side", choices=HASHES)
    cli.add_argument("--check", action="store_true")
    replay(**vars(cli.parse_args()))
