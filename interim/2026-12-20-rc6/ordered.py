"""Compare only the order condition at a near-edge Mohr-Coulomb return.

Use the two original diagnostic histories, including the increments that
did not reproduce in the default Rust implementation. Their status in
the archived default solver results must not change.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from refinements import HERE, MESH, controls, require

CASES = [
    (
        "rejectedJoint",
        "halfJoint",
        135,
        32,
        39,
        "0e6b77ed01fa38297c5ce7ed7df82c9c0d3f54a0f3d214af24d3a9aafc7dde56",
    ),
    (
        "initial1345",
        "half1345",
        134.5,
        64,
        153,
        "cab3bb9abf1d01aaac07f5feff94a37ca93de758d54cdca8d98de3cf31484a71",
    ),
]


def check(work, exe, all_paths):
    cases = json.loads((HERE / "paths.json").read_bytes())["paths"]
    for key, pair, f, n, keep, digest in CASES:
        path = work / "diagnostics" / (key + ".npz")
        checked, _ = controls.inspect(path, exe, f, n, MESH, ordered=True)
        require(checked["sha256"] == digest)
        require(checked["history"][:keep] == cases[pair]["history"][:keep])
        require(
            checked["rust"]["increments"] == (40 if key == "rejectedJoint" else 156)
        )
        standard = controls.replay(exe, path, f / 100, include_residuals=True)
        ordered = controls.replay(
            exe, path, f / 100, ordered=True, include_residuals=True
        )
        expected = np.array(checked["history"])[:, 2]
        errors = np.abs(standard["residuals"] - expected)
        after = np.abs(ordered["residuals"] - expected)
        at = 39 if key == "rejectedJoint" else 154
        require(
            np.flatnonzero(errors > 2e-12).tolist() == [at] and after.max() <= 2e-12
        )
        print(
            key,
            at + 1,
            "absolute difference",
            errors[at],
            "ordered",
            after[at],
            flush=True,
        )
    if all_paths:
        for key, item in cases.items():
            check, _ = controls.inspect(
                work / (key + ".npz"),
                exe,
                item["factor"] * 100,
                item["steps"],
                MESH,
                ordered=True,
            )
            require(
                check["sha256"] == item["sha256"]
                and check["history"] == item["history"]
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("exe", type=Path)
    p.add_argument("--all-paths", action="store_true")
    check(**vars(p.parse_args()))
