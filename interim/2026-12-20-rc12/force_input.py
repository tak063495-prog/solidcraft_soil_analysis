"""Export just the authenticated candidate displacements through increment 882."""

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc11"))
from moments import candidate_field


def export(surf, work):
    for side in ("plus", "minus"):
        src = surf / f"surface-{side}.npz"
        dst = work / src.name
        field, _ = candidate_field(src, 882, side)
        with np.load(src) as z:
            prefix = z["u"][:25]
        np.testing.assert_array_equal(prefix[-1], field)
        with dst.open("xb") as fp:
            np.savez_compressed(fp, u=prefix)
        candidate_field(dst, 882, side)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("surf", type=Path)
    p.add_argument("work", type=Path)
    export(**vars(p.parse_args()))
