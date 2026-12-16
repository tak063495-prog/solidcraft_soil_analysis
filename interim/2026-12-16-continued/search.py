"""Try alternative increasing gravity sequences from the same Tri6 checkpoint."""

from dataclasses import dataclass

import numpy as np
from original_tri6 import require

F = 1.35


@dataclass
class State:
    rows: list
    hist: list
    stress: np.ndarray

    @property
    def load(self):
        return self.rows[-1][0]

    def predictor(self, goal, span):
        if not span:
            return np.zeros_like(self.hist[-1])
        i = max(0, len(self.hist) - span - 1)
        return (self.hist[-1] - self.hist[i]) * (
            (goal - self.load) / (self.load - self.rows[i][0])
        )


def trial(m, from_, goal, span, limit):
    require(
        from_.load < goal <= 1.0 and span >= 0 and len(from_.hist) >= 2, "invalid load"
    )
    seed = from_.predictor(goal, span)
    return probe(m, from_, goal, seed, limit)


def probe(m, from_, goal, seed, limit=32):
    require(from_.load < goal <= 1.0, "non-increasing load")
    stress = from_.stress
    result = m.newton(seed, stress, goal, F, [0.0], limit)
    if result is None:
        return
    dv, _, steps = result
    v = from_.hist[-1] + dv
    error, _, s, _, plastic, strain = m.evaluate(
        v - from_.hist[-1], stress, goal, F, False
    )
    require(error < 1.0e-9, "unbalanced checkpoint")
    return State(
        from_.rows + [[goal, error, plastic, strain, steps]], from_.hist + [v], s
    )


def write(m, state, path):
    with path.open("xb") as f:
        np.savez_compressed(
            f,
            coords=m.coords,
            cells=m.cells,
            free=m.free,
            ids=m.ids,
            load=m.load,
            u=np.array(state.hist),
            progress=np.array(state.rows),
            stress=state.stress,
            factor=F,
            diagonal=m.diagonal,
            midpoints=False,
        )


def initial(m, path, counts):
    rows, hist, _, s = m.prefix(path, max(counts), F)
    result = {max(counts): State(rows, hist, s)}
    for k in counts:
        if k not in result:
            data, history, _, stress = m.prefix(path, k, F)
            result[k] = State(data, history, stress)
    return result
