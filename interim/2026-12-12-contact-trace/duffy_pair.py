"""Compare slip vectors point by point on two common grids over all accepted steps."""

import argparse
import subprocess
from pathlib import Path

import numpy as np
from normal_paths import SECOND, sources
from pressure_audit import blocks, geometry, trace
from pressure_balance import shear_rule
from pressure_report import HASHES, HERE, NAMES, TOL, digest, load, write
from tangent_path import SOLVER, STEPS, binary, fields, tangential
from tangent_report import segment
from traction_replay import balance_inputs

DRIVER = HERE / "duffy_pair.rs.inc"


def build(folder, check):
    # Use the exact material and point implementations from the frozen replay.
    kernel, _ = SOLVER.read_bytes().split(b"fn main() {")
    src = folder / "paired.rs"
    data = kernel + DRIVER.read_bytes()
    exe = (folder / "paired.exe").resolve()
    if not check:
        folder.mkdir(parents=True, exist_ok=False)
        with src.open("xb") as f:
            f.write(data)
        subprocess.run(["rustc", "--edition=2024", "-O", src, "-o", exe], check=True)
    if src.read_bytes() != data:
        raise ValueError("different pair replay")
    return exe


def accepted(parent, side, ix, depth):
    folder = parent / side
    source = load(SECOND / side / "audit.json")
    rule = shear_rule(ix, None, None, depth)[2]
    record = load(folder / "record.json")
    if record["depth"] != 9:
        raise ValueError("wrong pressure depth")
    rows = [a for _, a in blocks(folder, side, source, rule=rule)]
    return {k: np.vstack([row[k] for row in rows]) for k in ("u", "steps", "signed")}


def distance(delta, reference, ix):
    num = float(np.sqrt(delta[ix].sum()))
    den = float(np.sqrt(reference[ix].sum()))
    return {"difference": num, "reference": den, "relative": num / den if den else None}


def measure(out, n, common, reference, masks, depth):
    f, a, sq_a, _ = fields(out / "left.bin", n)
    g, b, sq_b, counts = fields(out / "right.bin", n)
    delta = np.fromfile(out / "difference.bin", dtype="<f8")
    if delta.shape != (STEPS,) or not np.isfinite(delta).all() or np.any(delta < 0):
        raise ValueError("invalid squared slip differences")
    # The spatial mean cannot exceed the L2 norm on the unit interface.
    if np.any(np.linalg.norm(a - b, axis=1) > np.sqrt(delta) + 1e-14) or np.any(
        np.sqrt(delta) > np.sqrt(sq_a) + np.sqrt(sq_b) + 1e-14
    ):
        raise ValueError("invalid spatial difference")
    left = tangential(f, *common[0])
    right = tangential(g, *common[1])
    if depth == 5:
        np.testing.assert_array_equal(counts[:, 3], reference["steps"][:, 4])
        np.testing.assert_allclose(b, reference["signed"], rtol=0, atol=1e-13)
        if not np.all(right < TOL) or np.any(right > reference["steps"][:, 0] + 2e-12):
            raise ValueError("failed to reproduce the finer solution")
    return {
        name: {
            "left": segment(left, ix),
            "right": segment(right, ix),
            "slip": distance(delta, sq_b, ix),
            "signed_integral": distance(
                np.sum((a - b) ** 2, axis=1), np.sum(b**2, axis=1), ix
            ),
        }
        for name, ix in masks.items()
    }


def replay(first, second, base, side, check):
    folder = base / side
    exe = build(folder, check)
    g = geometry()
    clock, _, _, ids, other, ix, *_ = sources(g, side)
    masks = {
        "all": np.arange(STEPS),
        "anchors": np.flatnonzero((clock[:, 1] * 64) % 1 == 0),
    }
    if len(masks["anchors"]) != 448:
        raise ValueError("wrong observation count")
    masks.update(
        {name: np.flatnonzero(clock[:, 0] == i) for i, name in enumerate(NAMES)}
    )
    common = []
    info = {
        "side": side,
        "source": digest(folder / "paired.rs"),
        "binary": digest(exe),
        "records": {},
        "jumps": {},
        "grids": {},
        "full_history_relative_upper": None,
    }
    for depth, parent in ((4, first), (5, second)):
        info["records"][str(depth)] = digest(parent / side / "record.json")
        data = accepted(parent, side, ix, depth)
        u = data["u"]
        info["jumps"][str(depth)] = binary(
            folder / f"jump-{depth}.bin", trace(u, ids, other), check
        )
        before, _, scale = balance_inputs(g, clock, u, ids, other)
        common.append((before, scale))
    for depth in (5, 6):
        if not check and (base / "stop").exists():
            raise InterruptedError("pair stop requested")
        out = folder / str(depth)
        if not check:
            out.mkdir()
        shape, w, rule = shear_rule(ix, None, None, depth)
        path = out / "grid.bin"
        if binary(path, np.column_stack([w, shape]), check) != rule["sha256"]:
            raise ValueError("wrong grid")
        if not check:
            subprocess.run(
                [
                    exe,
                    folder / "jump-4.bin",
                    folder / "jump-5.bin",
                    path,
                    out,
                    base / "stop",
                ],
                check=True,
            )
        results = measure(out, len(w), common, data, masks, depth)
        info["grids"][str(depth)] = {
            "rule": rule,
            "comparisons": results,
            "results": {
                k: digest(out / f"{k}.bin") for k in ("left", "right", "difference")
            },
        }
        print(side, depth, results["all"], flush=True)
    write(info, folder / "comparison.json", check)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("first", "second", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("side", choices=HASHES)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    replay(args.first, args.second, args.output, args.side, args.check)
