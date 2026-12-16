"""Replay archived displacements in Python and Rust and measure all 661 locations."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-refinement"))
from advance import plane, require
from plane_report import REFERENCE, SOURCE
from quad import Quad
from slope_audit import audit
from substep import Partitioned


def measure(root, exe, names):
    encoded = json.dumps(
        json.loads(SOURCE.read_bytes()),
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode()
    require(
        hashlib.sha256(encoded).hexdigest() == REFERENCE,
        "different reference displacement",
    )
    require(names and len(set(names)) == len(names), "expected distinct cases")
    result = {}
    samples = {}
    for name in names:
        path = root / (name + ".npz")
        with np.load(path, allow_pickle=False) as saved:
            tag = str(saved.get("diagonal", "original"))
            custom = None
            tip = {}
            if tag.startswith("q8-"):
                nx, nz, order = map(int, tag.split("-")[1:])
                custom = Quad(nx, nz, order)
            if "partitions" in saved:
                parts = saved["partitions"]
                first = np.flatnonzero(parts != 1)
                require(
                    len(first) > 0 and min(first) > 0, "missing unsubdivided prefix"
                )
                k = int(first[0])
                start = float(saved["progress"][k - 1, 0])
                custom = Partitioned(start, int(parts[k]))
                tip = {"prefix": k, "parts": int(parts[k]), "switch": start}
            m = custom if custom is not None else plane.Plane(4, 2, diagonal=tag)
            field = m.full(saved["u"][-1])[m.ids]
            require(field.shape == m.target.shape == (661, 2), "missing observations")
            data = audit(path, exe, model=custom)
            values = np.array(data.pop("history"))
            require(
                values[-1, 0] == data["rust"]["progress"]
                and data["mode"] == "fixed"
                and np.all(values[:, 1] == 1.35),
                "different path",
            )
            if name.startswith(("tail", "qt", "retry")):
                if name.startswith("retry"):
                    base_name = name[5:]
                    k = int(saved["kept"])
                    require(
                        k >= 2 and k + 1 == len(values) and values[-1, 0] == 1,
                        "bad rollback",
                    )
                else:
                    base_name = "q3n2s32" if name.startswith("tail") else "quarter32"
                    k = 32
                require(base_name in names, "missing base case")
                with np.load(root / (base_name + ".npz")) as base:
                    for key in ["progress", "u"]:
                        np.testing.assert_array_equal(saved[key][:k], base[key][:k])
                    cap = (
                        min(1 / 32, np.diff(base["progress"][:, 0], prepend=0).max())
                        if name.startswith("retry")
                        else 1 / int(name.removeprefix("tail").removeprefix("qt"))
                    )
                    require(
                        np.diff(values[k - 1 :, 0]).max() <= cap, "incorrect increment"
                    )
                tip.update(
                    restart=base_name,
                    prefix=k,
                    switch=values[k - 1, 0],
                    max_step_after_restart=float(np.diff(values[k - 1 :, 0]).max()),
                )
            if values[-1, 0] == 1.0:
                samples[name] = field
                require(
                    abs(
                        np.linalg.norm(field - m.target) / np.linalg.norm(m.target)
                        - data["relative_l2"]
                    )
                    < 1.0e-14,
                    "incorrect norm",
                )
                data["xz_l2"] = (
                    np.linalg.norm(field - m.target, axis=0)
                    / np.linalg.norm(m.target, axis=0)
                ).tolist()
            data.update(
                tip,
                nodes=len(m.coords),
                peak_mm=values[-1, 2],
                area_m2=float(m.w.sum()),
            )
            result[name] = data
            print(
                name,
                values[-1, 0],
                data.get("relative_l2"),
                data["rust"]["relative_free_residual"],
                flush=True,
            )
    diffs = {}
    for first, last in (
        ("tail64", "tail128"),
        ("tail128", "tail256"),
        ("q3n2s32", "tail256"),
        ("st8", "st32"),
        ("quarter", "quarter32"),
        ("quarter32", "qt64"),
        ("qt64", "qt256"),
        ("tail256", "retrytail512"),
        ("qt64", "retryqt128"),
    ):
        if first in samples and last in samples:
            diffs[first + "-" + last] = float(
                np.linalg.norm(samples[first] - samples[last])
                / np.linalg.norm(samples[last])
            )
    return {"reference": REFERENCE, "cases": result, "relative_to_second": diffs}


if __name__ == "__main__":
    root, exe, out = map(Path, sys.argv[1:4])
    info = measure(root, exe, sys.argv[4:])
    with out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(info, f, indent=2, allow_nan=False)
        f.write("\n")
