"""Check new closed-contact trajectories, optionally regenerating every field."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from active_contact import inspect, require, solve
from verify_active import check


def recheck(folder, parent=None, repeat=False):
    data = json.loads(Path(__file__).with_name("adaptive.json").read_bytes())
    for k, pair in data.items():
        for side, item in pair.items():
            level = int(k)
            path = folder / f"d{k}{side}.npz"
            require(
                hashlib.sha256(path.read_bytes()).hexdigest() == item["hash"],
                "different archive",
            )
            with np.load(path, allow_pickle=False) as z:
                require(
                    str(z["side"]) == side and int(z["depth"]) == level,
                    "wrong metadata",
                )
                np.testing.assert_array_equal(z["stats"], item["stats"])
                np.testing.assert_array_equal(z["residual"], item["residual"])
                u = z["u"]
                require(u.shape == (48, 750), "incomplete trajectory")
                ratios = inspect(u, side, level)
                np.testing.assert_allclose(ratios, z["residual"], rtol=0, atol=1e-14)
                if repeat:
                    result, stats = solve(side, level, item["last"])
                    np.testing.assert_array_equal(stats, z["stats"])
                    np.testing.assert_allclose(result, u, rtol=0, atol=1e-15)
            if parent is not None:
                require(
                    check(parent, path, side, level, item["last"]) == item,
                    "different enclosures",
                )
            print("verified", k, side, max(ratios), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument(
        "--parent", type=Path, help="original weekly archives for slip bounds"
    )
    cli.add_argument("--repeat", action="store_true")
    recheck(**vars(cli.parse_args()))
