"""Rebuild the archived quadrature in a fresh temporary directory."""

import argparse
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc11"))
from moments import c, prepare, require

# isort: split
from patch_dump import PINS


def regenerate(work, side, workers, full):
    require(work.is_dir() and workers > 0 and side in ("plus", "minus"))
    levels = (9, 14) if full else (9,)
    inputs = {level: f"ep882{side}.depth-{level}.json" for level in levels}
    for level, name in inputs.items():
        require(c.digest(work / name) == PINS[882, side, level])
    with TemporaryDirectory() as folder:
        dest = Path(folder)
        prepare(dest, work, work, side, workers, 882, 14, coarse_only=not full)
        for level, name in inputs.items():
            require(c.digest(dest / name) == PINS[882, side, level])
            print("regenerated", side, level, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("side", choices=("plus", "minus"))
    p.add_argument("--workers", type=int, default=6)
    p.add_argument(
        "--full",
        action="store_true",
        help="Include the longer depth 14 to 19 integration",
    )
    regenerate(**vars(p.parse_args()))
