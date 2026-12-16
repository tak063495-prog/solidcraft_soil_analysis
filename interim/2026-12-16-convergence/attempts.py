"""Report exploratory load paths separately, including those stopped at a cutback."""

import json
import sys
from pathlib import Path

import numpy as np
from plane import require
from plane_report import sha, verify


def summarize(root, exe, key, n, q, steps):
    file = root / (key + ".npz")
    with np.load(file, allow_pickle=False) as a:
        p = a["progress"]
        end = float(p[-1, 0])
        widths = np.diff(p[:, 0], prepend=0.0)
        require(
            widths.min() > 0 and widths.max() <= 1 / steps + 1e-15 and 0 < end <= 1,
            "bad path",
        )
        require(np.isfinite(p).all() and p[:, 1].max() < 1e-9, "unbalanced step")
        row = {
            "elements": 400 * n * n,
            "quadrature_points": 3 if q == 2 else 7,
            "sha256": sha(file),
            "max_step": 1 / steps,
            "increments": len(p),
            "reached": end,
            "completed": end == 1,
            "relative_free_residual": float(p[:, 1].max()),
        }
        result = verify(file, n, steps, exe, end, order=q)[0]
        if end == 1:
            row.update(result)
        else:
            row["rust"] = result
        return row


if __name__ == "__main__":
    root, exe = map(Path, sys.argv[1:3])
    data = {}
    for key in sys.argv[3:]:
        if key == "quad16":
            prefix, step = "2q5", "16"
        else:
            prefix, step = key.removeprefix("sl").split("s")
        n, q = map(int, prefix.split("q"))
        item = summarize(root, exe, key, n, q, int(step.removesuffix("f")))
        data[key] = item
        print(key, item["reached"], item["relative_free_residual"], flush=True)
    (root / "attempts.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
