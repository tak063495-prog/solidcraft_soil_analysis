"""Test sensitivity to inserting one balanced midpoint without changing the mesh."""

import argparse
import hashlib
import json

from verify import HERE, Path, measure, np, require, rust, source


def check(work, exe):
    m, base, p, seeds = source(work)
    mid = base.load + (p - base.load) * 0.5
    with np.load(work / "substeps.npz") as z:
        keys, shifts, du = z["keys"], z["shift"], z["du"]
    require(
        keys.tolist() == [[2, 2], [2, 3]] and np.array_equal(*shifts),
        "different trials",
    )
    node, _shift, point = measure(m, base, shifts[0], mid)
    rows = []
    fields = []
    for (_, i), d in zip(keys, du, strict=True):
        state, _v, last = measure(m, node, d, p)
        last["rust"] = rust(m, state, exe)
        total = state.hist[-1] - base.hist[-1]
        last.update(
            seed=int(i + 1),
            total_work=float(m.load @ total),
            total_mm=float(np.linalg.norm(m.full(total), axis=1).max() * 1000),
            nearest_mm=float(
                min(
                    np.linalg.norm(m.full(total - s), axis=1).max() * 1000
                    for s in seeds
                )
            ),
        )
        rows.append(last)
        fields.append(m.full(total))
        print(i + 1, last, flush=True)
    distance = float(np.linalg.norm(fields[0] - fields[1], axis=1).max() * 1000)
    require(
        distance < 1e-4 and min(row["nearest_mm"] for row in rows) > 1e-4,
        "wrong separation",
    )
    return {
        "sha256": hashlib.sha256((work / "substeps.npz").read_bytes()).hexdigest(),
        "start": base.load,
        "mid": point,
        "rows": rows,
        "distance_mm": distance,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    doc = check(args.work, args.exe)
    if args.out:
        with args.out.open("x", newline="\n") as f:
            json.dump(doc, f, indent=2, allow_nan=False)
            f.write("\n")
    else:
        require(
            doc == json.loads((HERE / "halves.json").read_bytes()),
            "different midpoint response",
        )
