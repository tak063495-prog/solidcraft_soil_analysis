"""Search for a stress field. Certify only by the independent integer checks."""

import sys
from pathlib import Path

import numpy as np
from rotation import require
from scipy import sparse

# isort: split
import airy
from limit_proof import inspect, save


def proposal(A, b, c, neq):
    import clarabel as cl

    require(neq == 0 and len(b) % 3 == 0, "unexpected constraints")
    n = len(c)
    cones = [cl.SecondOrderConeT(3) for _ in range(len(b) // 3)]
    settings = cl.DefaultSettings()
    settings.max_threads = 1
    settings.verbose = False
    settings.max_iter = 140
    settings.static_regularization_constant = 1e-11
    settings.tol_gap_abs = settings.tol_gap_rel = 1e-5
    candidate = cl.DefaultSolver(
        sparse.csc_matrix((n, n)), c, A.tocsc(), b, cones, settings
    ).solve()
    print(candidate.status, candidate.iterations, flush=True)
    # Even an optimizer success cannot certify the rounded stress field.
    # An interrupted iterate is also usable as a trial if verification passes.
    return np.asarray(candidate.x), float(candidate.obj_val)


def search(root, n, k):
    state, _, peak = airy.stress(airy.operator(n), k / 1000, optimizer=proposal)
    print("candidate", n, k, peak, flush=True)
    require(np.isfinite(state).all() and peak < 0, "no admissible candidate")
    np.save(root / f"stress-{n}-{k}", state)
    file, _ = save(root, root / "proofs", "stress", n, k)
    return inspect(file)


if __name__ == "__main__":
    print(search(Path(sys.argv[1]), *map(int, sys.argv[2:])))
