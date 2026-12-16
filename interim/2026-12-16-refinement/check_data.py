"""Check the extracted Data ZIP against versioned summaries, then replay the slope paths."""

import json
import sys
from pathlib import Path

import numpy as np
from contact_report import read
from slope_audit import audit, require, sha

ART = Path(__file__).resolve().parent / "data"


def check(root, exe):
    slope = json.loads((ART / "slope.json").read_bytes())["paths"]
    contact = json.loads((ART / "contact.json").read_bytes())
    static = {
        "slope.json",
        "contact.json",
        "plus.csv",
        "minus.csv",
        "plus.normal.json",
        "minus.normal.json",
    }
    files = (
        static
        | {name + ".npz" for name in slope}
        | {
            level + side + suffix
            for side in ("plus", "minus")
            for level in ("seven", "eight")
            for suffix in (".npz", ".verified.npz")
        }
    )
    lines = (root / "SHA256SUMS.txt").read_text(encoding="ascii").splitlines()
    hashes = {name: digest for digest, name in (line.split("  ", 1) for line in lines)}
    require(
        len(lines) == len(files) and files == hashes.keys(),
        "unexpected archive inventory",
    )
    for name in files:
        require(sha(root / name) == hashes[name], name)
        if name in static:
            require(sha(ART / name) == hashes[name], "different reference " + name)
    for side, d in contact.items():
        table = np.loadtxt(root / (side + ".csv"), delimiter=",", skiprows=1)
        u, p, s, a = read(root / ("seven" + side + ".npz"), d["source"], side, 7, 6)
        v, q, t, b = read(root / ("eight" + side + ".npz"), d["source"], side, 8, 5)
        require(a == d["seven"] and b == d["eight"], "changed replay stats")
        nodes = np.linalg.norm((u - v).reshape(4156, -1, 3), axis=2).max(axis=1) * 1e9
        loads = np.linalg.norm(p - q, axis=2).max(axis=1)
        np.testing.assert_array_equal(table[:, 0], np.arange(1, 4157))
        # The CSV contains 12 significant digits.
        np.testing.assert_allclose(
            table[:, 3:],
            np.column_stack([nodes, s[:, 0], t[:, 0], loads]),
            rtol=5.1e-12,
            atol=0,
        )
        print(side, len(nodes), "d7/d8 rows checked", flush=True)
    for name, expected in slope.items():
        actual = audit(root / (name + ".npz"), exe)
        require(actual["sha256"] == expected["sha256"], "different displacement path")
        np.testing.assert_allclose(
            actual["history"], expected["history"], rtol=1e-11, atol=2e-12
        )
        require(
            actual["rust"]["increments"] == expected["rust"]["increments"],
            "different path length",
        )
        print(name, len(actual["history"]), "increments checked", flush=True)


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
