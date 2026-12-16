"""Attempt full load directly from the original stress history at multiple prefixes."""

import argparse
import hashlib
import json
from pathlib import Path

from window import Probe, load, plane, solve, write


def trials(src, out):
    m = Probe()
    data = {
        "sha256": hashlib.sha256(src.read_bytes()).hexdigest(),
        "full_candidate": False,
        "runs": [],
    }
    for k, hold in [(62, True), (60, False)]:
        base, q, u = load(m, src, k)
        record = {"keep": k, "hold": hold, "trials": []}
        data["runs"].append(record)
        for target in [1.0]:
            try:
                state = solve(m, base, q, u, target, 0.1, hold, 10)
            except plane.NoReturn:
                state = None
            record["trials"].append({"target": target, "solved": state is not None})
            print(k, target, state is not None, flush=True)
            if state is not None:
                write(m, state, out.with_suffix(f".{k}.npz"))
                data["full_candidate"] = True
    with out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("src", type=Path)
    parser.add_argument("out", type=Path)
    trials(**vars(parser.parse_args()))
