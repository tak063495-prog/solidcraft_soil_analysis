"""Compare only matched loading, with no extrapolation to full gravity."""

import itertools
import json
import sys
from pathlib import Path

import numpy as np
from plane_report import verify


def matched(folder, exe):
    sequence = None
    samples = []
    details = {}
    for n in (1, 2, 4):
        name = f"sl{n}q2s64" + ("match" if n != 4 else "")
        check, loads, field = verify(
            folder / (name + ".npz"), n, 64, exe, 0.6475677490234375
        )
        if sequence is None:
            sequence = loads
        np.testing.assert_array_equal(sequence, loads)
        details[name] = check
        samples.append(field)
        print(name, check, flush=True)

    def norms(a):
        return np.linalg.norm(a, axis=(1, 2))

    return {
        "rust": details,
        "loads": sequence.tolist(),
        "relative_l2": [
            (norms(a - b) / norms(b)).tolist() for a, b in itertools.pairwise(samples)
        ],
    }


if __name__ == "__main__":
    root, exe = map(Path, sys.argv[1:])
    result = matched(root, exe)
    for d in result["relative_l2"]:
        print(d[-1], max(d))
    (root / "matched.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
