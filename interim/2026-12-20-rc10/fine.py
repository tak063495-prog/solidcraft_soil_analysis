"""Refine both shoulders of the largest coarse sampled load at fixed history."""

import sys

from arc import F, Path, Solver, np, project, read, require, start


def refine(work):
    m = Solver()
    q, _, f = read(m, work / "baseA.npz")
    base = start(m, work / "deep.npz", 122)
    require(f == F and q[55] > base.load == (q[54] + q[55]) / 2, "prefix")
    ref = m.load @ base.predictor(q[55], 1)
    gauge = m.load / ref
    with np.load(work / "responses.npz") as z:
        ticks = z["ticks"]
        p = z["load"]
        du = z["du"]
    j = int(np.argmax(p))
    extra = []
    for i in range(j - 1, j + 1):
        require(ticks[i + 1] - ticks[i] == 1, "resolution")
        for k in range(1, 32):
            a = k / 32
            t = int(ticks[i]) * 32 + k
            ratio = t / 1024
            seed = (1 - a) * du[i] + a * du[i + 1]
            result = project(
                m, base, seed, (1 - a) * p[i] + a * p[i + 1], gauge, ratio, 20
            )
            if result is None:
                continue
            delta, load, _ = result
            require(base.load < load <= q[55], "outside interval")
            extra.append((t, load, delta))
            print(t, load, m.iterations, flush=True)
    with (work / "fine.npz").open("xb") as fp:
        np.savez_compressed(
            fp,
            ticks=[t for t, _, _ in extra],
            load=[p for _, p, _ in extra],
            du=np.array([d for _, _, d in extra]),
        )
    print("refined", len(extra), max(x[1] for x in extra))


if __name__ == "__main__":
    refine(Path(sys.argv[1]))
