"""Export block centers and uncertainty bounds from an unmodified preflight calculation."""

import argparse
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-extension"))
from preflight import trial


def save(base, side, step, out):
    parts = {}

    def capture(c, e, k, b, den):
        parts.update(
            center=c.tolist(), radius=e.tolist(), k=int(k), unit=int(b), den=int(den)
        )

    parts["baseline"] = trial(base, side, step, capture=capture)
    with out.open("xb") as fp:
        fp.write(
            gzip.compress(
                json.dumps(parts, separators=(",", ":"), allow_nan=False).encode(),
                mtime=0,
            )
        )
    print(parts["baseline"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=Path)
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("step", type=int)
    cli.add_argument("out", type=Path)
    save(**vars(cli.parse_args()))
