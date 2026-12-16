"""Recreate the common gravity prefix without loading stored displacements."""

import json
import sys
from pathlib import Path

from original_tri6 import HERE, plane, require


def run(dest):
    levels = json.loads((HERE / "prefix.json").read_bytes())
    require(
        len(levels) == 60 and levels[-1] == 0.9888916015625 and not dest.exists(),
        "invalid prefix controls",
    )
    final = plane.Plane(4, 2).solve(1.35, 16, dest, targets=levels)
    require(final == levels[-1], "incomplete prefix")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
