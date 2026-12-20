"""Insert a common intermediate equilibrium before testing all five predictors."""

from perturb import Path, np, source, sys, trial

# isort: split
from arc import trial as advance
from verify import measure


def run(work):
    m, base, p, seeds = source(work)
    m.iterations = 0
    print(base.load, p, flush=True)
    rows = []
    for denom in (128, 64, 32, 16, 8, 4, 2):
        mid = base.load + (p - base.load) / denom
        node = advance(m, base, mid, base.predictor(mid, 1), 35)
        if node is None:
            print("failed", denom, flush=True)
            continue
        shift = node.hist[-1] - base.hist[-1]
        print(denom, mid, m.load @ shift, flush=True)
        for i, v in enumerate(seeds):
            d = trial(m, node, p, v - shift)
            if d is None:
                extra = advance(m, node, p, v - shift, 30)
                if extra is None:
                    print(denom, i + 1, "fail", flush=True)
                    continue
                d = extra.hist[-1] - node.hist[-1]
            _, v1, point = measure(m, node, d, p)
            print(
                denom,
                i + 1,
                float(m.load @ (v1 + shift)),
                point["residual"],
                flush=True,
            )
            rows.append((denom, i, shift, d))
    with (work / "substeps.npz").open("xb") as f:
        np.savez_compressed(
            f,
            keys=[v[:2] for v in rows],
            shift=[v[2] for v in rows],
            du=[v[3] for v in rows],
        )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
