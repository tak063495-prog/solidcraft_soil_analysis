"""Export the material replay inputs as compact reference-point and load histories."""

import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "tests/data/griffiths_2d_reference.json"


def table(path, header, rows):
    with path.open("w", newline="", encoding="utf8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def export(root, folder):
    raw = (root / "bench-final.json").read_bytes()
    bench = json.loads(raw)
    source = json.loads(SOURCE.read_bytes())
    digest = hashlib.sha256(
        json.dumps(
            source, sort_keys=True, separators=(",", ":"), allow_nan=False
        ).encode()
    ).hexdigest()
    if bench["reference"] != digest:
        raise ValueError("different reference")
    coords = np.array(source["nodes"])[:, 1:3]
    target = np.array(source["displacement_xz_m"])
    fields = {"reference": target}
    history = []
    for name, info in bench["cases"].items():
        path = root / (name + ".npz")
        if hashlib.sha256(path.read_bytes()).hexdigest() != info["sha256"]:
            raise ValueError("different archive")
        with np.load(path, allow_pickle=False) as a:
            ids = a["ids"]
            np.testing.assert_allclose(a["coords"][ids], coords, atol=1e-12, rtol=0)
            levels = a["progress"]
            if (
                len(levels) != info["rust"]["increments"]
                or levels[-1, 0] != info["rust"]["progress"]
            ):
                raise ValueError("different history")
            v = np.zeros(a["free"].size)
            for i, (row, u) in enumerate(zip(levels, a["u"], strict=True), 1):
                v[a["free"]] = u
                disp = v.reshape(-1, 2)[ids]
                peak = 1000 * np.linalg.norm(disp, axis=1).max()
                history.append([name, i, row[0], peak, row[1]])
            if levels[-1, 0] == 1.0:
                np.testing.assert_allclose(
                    np.linalg.norm(disp - target) / np.linalg.norm(target),
                    info["relative_l2"],
                    atol=1.0e-14,
                    rtol=0,
                )
                fields[name] = disp
            elif "relative_l2" in info:
                raise ValueError("unloaded comparison")
    cols = [n + "_" + axis + "_m" for n in fields for axis in ("x", "z")]
    table(
        folder / "observations.csv",
        ["x_m", "z_m", *cols],
        np.column_stack((coords, *fields.values())),
    )
    table(
        folder / "history.csv",
        [
            "case",
            "increment",
            "gravity_fraction",
            "peak_at_661_mm",
            "solver_relative_residual",
        ],
        history,
    )
    (folder / "bench.json").write_bytes(raw)
    print(len(history), "increments;", len(fields) - 1, "completed")


if __name__ == "__main__":
    export(Path(sys.argv[1]), HERE)
