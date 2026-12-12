"""On 42,560 points replay the 10,640-point displacement history without rebalancing."""

import argparse
import json
from pathlib import Path

import numpy as np
from audit import TILES, WIDTH, arrays, material, read, references, surface
from compare import audit_record


def fixed(folder, sign):
    base, clock, _ = references()
    meta, steps, _, maxima = read(folder, sign, base, clock)
    audit_record(folder, sign, meta, steps, maxima)
    history = arrays(folder / "kinematics.npz", meta["files"]["kinematics.npz"])
    np.testing.assert_array_equal(
        history["clock"], np.column_stack([clock, np.full(len(clock), WIDTH)])
    )
    g = surface(sign, 2)
    for name, expected in [
        ("normal", [0, 0, 1]),
        ("kn", 1e6),
        ("kt", 2e5),
        ("mu", 0.3),
    ]:
        x = getattr(g.system, name)
        np.testing.assert_array_equal(x, np.broadcast_to(expected, x.shape))
    keep = np.any(g.scalar_c != 0, axis=0)
    c = np.ascontiguousarray(g.scalar_c[:, keep])
    previous = np.zeros((len(c), 3))
    tau = slip = np.zeros((len(c), 2))
    samples = []
    parts = 0
    for i, ((_, t), u) in enumerate(zip(clock, history["u"], strict=True), 1):
        jump = c @ u.reshape(-1, 3)[keep]
        count = np.maximum(
            1, np.ceil(np.linalg.norm(jump - previous, axis=1) / WIDTH)
        ).astype(int)
        q, ds, _ = material(previous, jump, tau, count)
        parts += int(count.sum())
        previous = jump
        tau = q[:, :2]
        slip = slip + ds
        if t * 64 == int(t * 64):
            samples.append([*(g.area @ slip), 0.0])
        if i % 1024 == 0:
            print(sign, i, flush=True)
    if len(samples) != 448 or not np.isfinite(samples).all():
        raise ValueError("invalid fixed history")
    return {
        "sign": sign,
        "history_sha256": meta["files"]["kinematics.npz"],
        "points": len(c),
        "partitions": parts,
        "signed_area_integral": samples,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("sign", choices=TILES)
    cli.add_argument("result", type=Path)
    args = cli.parse_args()
    value = fixed(args.folder, args.sign)
    with args.result.open("x", newline="\n") as out:
        print(json.dumps(value, indent=2, allow_nan=False), file=out)
