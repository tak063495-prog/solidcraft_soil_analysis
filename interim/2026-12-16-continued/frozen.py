"""Follow trial equilibria with the constitutive history held fixed at the last committed load."""

from itertools import pairwise

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from search import F, require


def predict(m, state, du, q):
    g, _, _, D, _, _ = m.evaluate(du, state.stress, q, F, True)
    require(g < 1e-9, "unbalanced predictor")
    n = len(m.w)
    C = sparse.bsr_matrix(
        (D * m.w[:, :, None], np.arange(n), np.arange(n + 1)), shape=(3 * n, 3 * n)
    )
    K = (m.BT @ (C @ m.B)).tocsc()
    lu = splu(
        K,
        permc_spec="MMD_AT_PLUS_A",
        diag_pivot_thresh=0.05,
        options={"SymmetricMode": True},
    )
    slope = lu.solve(m.load)
    require(np.linalg.norm(K @ slope - m.load) < 1e-6 * m.norm, "poor tangent")
    return slope


def replay(m, base, loads, seed=None):
    """Only the last trial is a committed increment. All trials reuse base.stress."""
    require(
        len(loads) >= 2
        and all(base.load < t <= 1.0 for t in loads)
        and all(a < b for a, b in pairwise(loads)),
        "invalid trial loads",
    )
    u = base.hist[-1]
    from search import probe, trial

    if seed is None:
        tip = trial(m, base, loads[0], 1, 40)
    else:
        tip = probe(m, base, loads[0], seed)
    require(tip is not None, "failed initial trial")
    for t in loads[1:]:
        v = tip.hist[-1] - u
        tangent = predict(m, base, v, tip.load)
        tip = probe(m, base, t, v + (t - tip.load) * tangent, 28)
        require(tip is not None, "failed continuation")
        print("corrected", t, tip.rows[-1][1], flush=True)
    return tip
