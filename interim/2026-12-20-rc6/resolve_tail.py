"""Re-equilibrate the tail at its exact accepted loads and recheck with Rust."""

import argparse
from pathlib import Path

import numpy as np
from branches import Solver, require
from refinements import MESH, controls


def resolve(path, out, exe, keep, steps, split, prefix):
    model = Solver()
    with np.load(path, allow_pickle=False) as z:
        f = float(z["factor"])
        loads = z["progress"][:, 0]
        reference = z["u"]
    require(0 < keep < len(loads), "no tail")
    if prefix:
        require(split is None, "cannot split a rejected tail")
        loads = loads[:keep]
    if split is not None:
        i = split - 1
        require(keep <= i < len(loads), "bad split")
        # Retain every original load, using interpolation only as a starting guess.
        loads = np.insert(loads, i, (loads[i - 1] + loads[i]) / 2)
        reference = np.insert(
            reference, i, (reference[i - 1] + reference[i]) / 2, axis=0
        )
    rows, hist, u, stress = model.prefix(path, keep, f)
    for k in range(keep, len(loads)):
        q = loads[k]
        delta = reference[k] - u
        for it in range(16):
            y = u + delta
            gap, res, after, D, n, eps = model.evaluate(y - u, stress, q, f, True)
            print(k + 1, it, gap, flush=True)
            if gap < 3e-12:
                break
            delta = delta + model.direction(D, res)
        else:
            raise ValueError("failed correction")
        rows.append([q, gap, n, eps, it])
        hist.append(y)
        u, stress = y, after
    with out.open("xb") as fp:
        np.savez_compressed(
            fp,
            coords=model.coords,
            cells=model.cells,
            free=model.free,
            ids=model.ids,
            load=model.load,
            u=np.array(hist),
            progress=np.array(rows),
            stress=stress,
            factor=f,
            diagonal=model.diagonal,
            midpoints=False,
        )
    controls.inspect(out, exe, f * 100, steps, MESH)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("path", "out", "exe"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--keep", type=int, required=True)
    cli.add_argument("--steps", type=int, required=True)
    cli.add_argument("--split", type=int)
    cli.add_argument(
        "--prefix",
        action="store_true",
        help="check only the prefix before the first rejected increment",
    )
    resolve(**vars(cli.parse_args()))
