"""Select additional spatial patches ahead of the archived mask, then audit the full mesh."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(
    0, str(Path(__file__).resolve().parent.with_name("2026-12-12-contact-gram"))
)
from contact_gram import load, chain, loc, proof, R
from nominal import run


def extend(ctx):
    original, _, gains, _, _ = chain.face.setup(ctx.sign)
    mask = np.zeros(len(gains), bool)
    mask[ctx.hist["parent"]] = True
    prior = int(mask.sum())
    zero = np.zeros((len(mask), 2))
    state = (zero, zero)
    for u in ctx.u:
        box = chain.face.expand(loc.box(original, u), gains * R)
        state, stick = chain.project(box, state, ctx.kt, ctx.kn * ctx.mu)
        mask |= ~stick
    mesh, parent = loc.refine(original, mask)
    red = chain.face.Reduction(mesh, np.concatenate([m[-2] for m in mesh]))
    A, ix = proof.p18.p15.fixed_inverse(red, ctx.kn, ctx.kt)
    np.testing.assert_array_equal(red.free, ctx.red.free)
    relative = np.linalg.norm(A - ctx.A) / np.linalg.norm(ctx.A)
    assert relative < 1e-10
    ctx.mesh, ctx.selected, ctx.red, ctx.A, ctx.ix = mesh, mask[parent], red, A, ix
    return dict(
        previous_patches=prior,
        refined_patches=int(mask.sum()),
        leaf_count=len(parent),
        relative_change_in_inverse=relative,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("sign", choices=["plus", "minus"])
    p.add_argument("--stop", type=int, default=840)
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--sweeps", type=int, default=4)
    args = p.parse_args()
    ctx = load(args.sign, args.stop)
    changes = extend(ctx)
    print(
        json.dumps(
            dict(run(ctx, args.depth, args.sweeps), mesh=changes),
            indent=2,
            allow_nan=False,
        )
    )
