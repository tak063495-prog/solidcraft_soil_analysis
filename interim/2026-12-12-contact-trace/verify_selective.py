"""Compare selective and uniform subdivision on the saved, uncorrected d6 path."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from branch_integral import integrate
from chain_balance import (
    HERE,
    STEP,
    build,
    check_layout,
    controls,
    digest,
    geometry,
    load,
    output,
    records,
    sources,
)
from selective_integral import compatible

TARGET = 855
ANCHOR = "4cb0dcac7d8a7f5fb78e80f872a087e6726f048b71364066e1045b81c7174a81"


def compare(parent, stop):
    if stop.exists():
        raise InterruptedError("stop requested")
    if digest(output(851)) != ANCHOR:
        raise ValueError("different anchor")
    anchor = load(output(851))
    g = geometry()
    free = np.isnan(g.constraint)
    with TemporaryDirectory(dir=stop.parent) as tmp:
        exe, code = build(Path(tmp), angular=True)
        if code != anchor["source"]:
            raise ValueError("different integrator")
        for side in ("plus", "minus"):
            if stop.exists():
                raise InterruptedError("stopped before path")
            _, _, u, ids, other, ix, *_ = sources(g, side)
            check_layout(g, ids, other, ix)
            meta = load(HERE / "duffy-6" / "comparison.json")["sides"][side]
            record, path, _ = records(parent, side, 6, meta, ix, u, free)
            if record != anchor["sides"][side]["record"]:
                raise ValueError("different d6 path")
            history = [controls(v, (ids, other, ix)) for v in path[STEP - 1 : TARGET]]
            if len(history) != 26:
                raise ValueError("incomplete history")
            compare_history(exe, history, ix, side, stop)


def compare_history(exe, history, ix, side, stop):
    observed = []

    def pilot(rows, bounds, proof, audit):
        if len(proof) != 1:
            raise ValueError("missing pilot witness")
        observed.append((rows, bounds, audit))

    def evaluate(base, adaptive=None):
        return integrate(
            exe,
            history,
            base,
            base + 5,
            workers=2,
            stop=stop,
            depth=5,
            indices=ix,
            gram=True,
            compare=True,
            witness=[],
            adaptive=adaptive,
        )

    selected, local = evaluate(7, pilot)
    ((old, prior, audit),) = observed
    full, uniform = evaluate(8)
    for a, b, c in zip(old, selected, full, strict=True):
        compatible(a, b)
        compatible(a, c)
        compatible(b, c)
    if (
        audit["refined_error"] >= audit["patch_error"]
        or 3 * audit["selected_error"] < 2 * audit["patch_error"]
    ):
        raise ValueError("unexpected selection")

    def gram(bounds):
        return min(bounds[0][1], bounds[1][1])

    print(
        side,
        audit["patches"],
        len(audit["selected"]),
        len(audit["retained"]),
        sum(r[0] for r in old),
        audit["additional_visits"],
        sum(r[0] for r in full),
        float(gram(local) / gram(prior)),
        float(gram(uniform) / gram(prior)),
        flush=True,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("--stop", type=Path, required=True)
    options = cli.parse_args()
    compare(options.parent, options.stop)
