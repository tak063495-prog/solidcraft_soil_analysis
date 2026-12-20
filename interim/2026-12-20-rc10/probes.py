"""Compare full signed and spatial slip on shared passive grids.

Accumulate each material substep on every trajectory independently.
The resulting ratios are samples, never continuous error bounds.
"""

import argparse
import json

from whole import HERE, Path, cycle, np, require, sha

# isort: split
from reference_fields import saved, sp


def evaluate(work, dense, weekly, side, depth):
    g, clock, E, free, h, w, *_ = cycle.problem(side, depth)
    _, _, data, _, _, ix, *_ = sp.chain.sources(g, side)
    key, raw = saved(weekly, side, ix, data, free)
    paths = [work / f"cycle{side}.npz", dense / f"fine{side}.npz"]
    labels = [
        HERE / f"whole-{side}.json",
        HERE.parent / "2026-12-20-rc9" / f"fine-{side}.json",
    ]
    fields = []
    for path, doc in zip(paths, labels, strict=True):
        require(sha(path) == json.loads(doc.read_bytes())["sha256"], "trajectory")
        with np.load(path) as z:
            fields.append(z["u"])
    fields.append(raw)
    jumps = [u @ E.T for u in fields]
    memory = [
        (np.zeros((len(w), 3)), np.zeros((len(w), 2)), np.zeros((len(w), 2)))
        for _ in jumps
    ]

    def norms(v):
        return [float(np.sqrt(w @ np.sum(v * v, axis=1))), float(np.linalg.norm(w @ v))]

    rows = []
    for i, row in enumerate(clock):
        for j, path in enumerate(jumps):
            prev, tau, total = memory[j]
            end = h @ path[i].reshape(25, 3)
            counts = cycle.count_steps(prev, end, row[2])
            force, slip, _ = cycle.material(prev, end, tau, counts)
            total += slip
            memory[j] = end, force[:, :2], total
        ref = memory[2][2]
        values = [*norms(ref), *norms(memory[0][2] - ref), *norms(memory[1][2] - ref)]
        if i < 829:
            require(max(values) == 0, "nonzero before sliding")
        else:
            rows.append([i + 1, *values])
        if (i + 1) % 512 == 0:
            print(i + 1, values, flush=True)
    data = np.asarray(rows)
    require(
        data.shape == (3327, 7)
        and np.isfinite(data).all()
        and np.all(data[:, 1:3] > 0),
        "reference",
    )
    for start in (3, 5):
        for i in range(2):
            diff = data[:, start + i]
            ref = data[:, 1 + i]
            ratio = diff / ref
            print(
                side,
                depth,
                start,
                i,
                ratio.max(),
                830 + int(ratio.argmax()),
                int(np.sum(ratio > 0.001)),
                max(diff[ref < 1e-6], default=0),
                flush=True,
            )
    return {
        "side": side,
        "depth": depth,
        "points": len(w),
        "sha256": [sha(p) for p in paths],
        "d6": key,
        "rows": rows,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("work", "dense", "weekly"):
        cli.add_argument(k, type=Path)
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("depth", type=int, choices=(3, 4))
    cli.add_argument("--save", action="store_true")
    args = cli.parse_args()
    doc = evaluate(args.work, args.dense, args.weekly, args.side, args.depth)
    dest = HERE / f"probes{args.depth}-{args.side}.json"
    if args.save:
        with dest.open("x", newline="\n") as fp:
            json.dump(doc, fp, allow_nan=False, separators=(",", ":"))
            fp.write("\n")
    else:
        require(json.loads(dest.read_bytes()) == doc, "probe mismatch")
