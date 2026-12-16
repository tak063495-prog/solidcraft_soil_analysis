"""Repeat every surface integration from archived fields, then check all free DOFs."""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = HERE.parent / "2026-12-16-refinement"
sys.path.insert(0, str(R))

from contact import require
from correct import digest, forces, readmodel
from model import create
from surface_audit import verify


def replay(data, out, side, workers):
    report = json.loads((data / f"surface-{side}.json").read_text(encoding="utf8"))
    with np.load(data / f"surface-{side}.npz") as archive:
        z = archive["jump"]
    require(report["direction"] == side and z.shape == (4156, 25, 3), "wrong data")
    create(data, out, side)
    model = readmodel(out, side)
    names = []
    for i, seg in enumerate(report["segments"]):
        lo, hi = seg["start"], seg["stop"]
        part = {(830, 1049): "a", (2003, 3613): "bc", (3706, 4156): "d"}[lo, hi]
        key = digest(z[lo - 2 : hi])
        require(key == seg["history"], "modified history")
        options = seg["rule"]
        f, e, meta = forces(out, model, z, part, workers=workers, **options)
        name = f"replay-{side}-{i}"
        names.append(name)
        with (out / (name + ".npz")).open("xb") as file:
            np.savez(
                file,
                base=z[lo - 1 : hi],
                f=f,
                e=e,
                meta=meta,
                range=[lo, hi],
                side=side,
                history_hash=key,
                options=json.dumps({**options, "side": side, "part": part}),
            )
    verify(out, side, names)
    with (
        np.load(data / f"surface-{side}.npz") as original,
        np.load(out / f"surface-{side}.npz") as replayed,
    ):
        for k, atol in (("jump", 0.0), ("u", 1e-14), ("traction", 2e-10)):
            np.testing.assert_allclose(original[k], replayed[k], rtol=0, atol=atol)


if __name__ == "__main__":
    import shutil

    data, out = map(Path, sys.argv[1:3])
    side = sys.argv[3]
    require(side in ("plus", "minus"), "direction")
    dest = out / (side + "857.npz")
    require(not dest.exists(), "use a fresh output folder")
    shutil.copyfile(data / dest.name, dest)
    replay(data, out, side, int(sys.argv[4]))
