"""Distinguish common load values from common increments on the 1/16 paths."""

import json
import sys
from pathlib import Path

import numpy as np
from plane import require
from plane_report import sha, verify


def compare(folder, exe):
    table = {}
    loads = {}
    fields = {}
    for n, key in [
        (1, "matched1-16"),
        (2, "matched2-16"),
        (2, "extra2-16"),
        (2, "mixed2-16"),
        (2, "sl2q2s16"),
        (4, "sl4q2s16"),
    ]:
        path = folder / (key + ".npz")
        with np.load(path, allow_pickle=False) as a:
            end = a["progress"][-1, 0]
        rust, loads[key], fields[key] = verify(path, n, 16, exe, end, history=True)
        table[key] = {"rust": rust, "loads": loads[key].tolist(), "sha256": sha(path)}
        print(key, end, flush=True)
    sequence = loads["matched1-16"]
    require(len(sequence) == 51 and sequence[-1] == 0.9818115234375, "wrong prefix")
    np.testing.assert_array_equal(loads["sl4q2s16"][: len(sequence)], sequence)
    direct = loads["matched2-16"]
    np.testing.assert_array_equal(direct, sequence[: len(direct)])
    for key in ["extra2-16", "mixed2-16"]:
        end = loads[key][-1]
        prescribed = sequence
        if key.startswith("mixed"):
            regular = loads["sl2q2s16"]
            start = np.intersect1d(regular, sequence)[-1]
            prescribed = np.r_[regular[regular <= start], sequence[sequence > start]]
        require(
            np.isin(prescribed[prescribed <= end], loads[key]).all(), "missing anchor"
        )
    keys = ["matched1-16", "sl2q2s16", "sl4q2s16"]
    common = np.intersect1d(sequence, loads[keys[1]])
    vals = [fields[k][np.searchsorted(loads[k], common)] for k in keys]

    def diff(i):
        a, b = vals[i : i + 2]
        return (
            np.linalg.norm(a - b, axis=(1, 2)) / np.linalg.norm(b, axis=(1, 2))
        ).tolist()

    return {
        "cases": table,
        "same_load_only": common.tolist(),
        "relative_l2": [diff(0), diff(1)],
    }


if __name__ == "__main__":
    root, exe = map(Path, sys.argv[1:])
    report = compare(root, exe)
    print(report["same_load_only"][-1], *[v[-1] for v in report["relative_l2"]])
    (root / "cutbacks.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
