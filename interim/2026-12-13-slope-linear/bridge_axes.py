"""Cache the archived displacement and force axes once, independently of the branch."""

import argparse
from pathlib import Path

import numpy as np
from compare import load, require
from experiment import HERE, ROOT
from force_native_path import axes
from force_native_session import session
from force_session import digest
from late_linear import DIM


def read(directory):
    result = []
    expected = load(HERE / "force-micro" / "summary.json")["axis"]
    for key in ("v", "u"):
        raw = (directory / f"{key}.bin").read_bytes()
        require(
            digest(raw) == expected[key] and len(raw) == 8 * DIM,
            "wrong singular vector",
        )
        result.append(np.frombuffer(raw, "<f8"))
    return result


def build(native, pilot, curve, output):
    require(
        output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and all(not output.is_relative_to(p) for p in (native, pilot, curve)),
        "fresh directory",
    )
    with session(native, lambda _: None) as worker:
        _, _, v, u = axes(worker, pilot, curve)
    output.mkdir()
    for k, x in zip(("v", "u"), (v, u), strict=True):
        with (output / f"{k}.bin").open("xb") as f:
            f.write(x.astype("<f8").tobytes())
    read(output)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("native", "pilot", "curve", "output"):
        cli.add_argument(name, type=lambda s: Path(s).resolve())
    build(**vars(cli.parse_args()))
