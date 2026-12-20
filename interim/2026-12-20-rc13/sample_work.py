"""Search each balanced step independently, always starting with its own increment."""

import sys

from probe_work import F, Path, Solver, measure, metric, np, optimize

# isort: split
from arc import read, require


def generate(work, key):
    m = Solver()
    q, h, f = read(m, work / f"{key}.npz")
    require(f == F and q[0] == 0.0, "invalid model")
    mat = metric(m)
    stress = np.zeros((len(m.w), 4))
    directions = []
    for i in range(1, len(h)):
        change = h[i] - h[i - 1]
        gap, _, stress, *_ = m.evaluate(change, stress, q[i], f, False)
        require(gap < 1.0e-9, "invalid equilibrium")
        seed = (
            change
            if np.linalg.norm(mat[1](change)) > 1.0e-12
            else np.random.default_rng(i).normal(size=len(m.load))
        )
        v = optimize(m, stress, seed, mat, 32)
        require(np.isfinite(v).all(), "invalid direction")
        directions.append(v)
        print("probe", key, i, q[i], measure(m, stress, v), flush=True)
    with (work / f"sample-{key}.npz").open("xb") as fp:
        np.savez_compressed(fp, v=directions)


if __name__ == "__main__":
    generate(Path(sys.argv[1]), sys.argv[2])
