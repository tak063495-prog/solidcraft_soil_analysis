"""Low-depth comparison on the two unmodified d6 paths. No acceptance test."""

import argparse
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from branch_integral import integrate as patched
from branch_integral import partition
from chain_balance import (
    HERE,
    STEP,
    build,
    check_layout,
    geometry,
    load,
    output,
    records,
    sources,
)
from slip_chain import controls
from slip_chain import integrate as serial

EXPECTED = {
    "plus": (
        Fraction(6780937382661852646796875, 11141460353568422474092118016),
        Fraction(1802006322319574937546875, 3713820117856140824697372672),
    ),
    "minus": (
        Fraction(13561874811196693253478125, 22282920707136844948184236032),
        Fraction(10812037972295941668640625, 22282920707136844948184236032),
    ),
}


def check(parent, stop):
    if stop.exists():
        raise InterruptedError("stopped before probe")
    g = geometry()
    anchor = load(output(847))
    with TemporaryDirectory(dir=stop.parent) as folder:
        exe, code = build(Path(folder), angular=True)
        if code != anchor["source"]:
            raise ValueError("different integration source")
        for side, expected in EXPECTED.items():
            _, _, u, ids, other, ix, *_ = sources(g, side)
            check_layout(g, ids, other, ix)
            meta = load(HERE / "duffy-6" / "comparison.json")["sides"][side]
            record, path, _ = records(
                parent, side, 6, meta, ix, u, np.isnan(g.constraint)
            )
            if record != anchor["sides"][side]["record"]:
                raise ValueError("different load path")
            history = [controls(v, (ids, other, ix)) for v in path[STEP - 1 : 849]]
            leaves = []
            for i in range(2):
                partition([b[i] for b in history], 4, leaves)
            if len(history) != 20 or len(leaves) != 109:
                raise ValueError("different patch count")
            rows, bounds = patched(
                exe, history, 6, 11, stop=stop, workers=1, indices=ix, gram=True
            )
            if stop.exists():
                raise InterruptedError("stopped before serial comparison")
            reference = serial(exe, history, 6, 11)
            for a, b in zip(rows, reference, strict=True):
                if a[:2] != b[:2]:
                    raise ValueError("different integration summary")
                np.testing.assert_array_equal(a[2], b[2])
            if sum(r[0] for r in rows) != 47946 or bounds != expected:
                raise ValueError("different force bounds")
            print(
                849,
                side,
                len(leaves),
                sum(r[0] for r in rows),
                *bounds,
                float(bounds[1] / bounds[0]),
                flush=True,
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("--stop", type=Path, required=True)
    args = parser.parse_args()
    check(args.parent, args.stop)
