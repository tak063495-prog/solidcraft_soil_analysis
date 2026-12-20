"""Replay increasing loads in the trials with several mandatory midpoints."""

import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from midpoint_check import HERE, inspect, np, require


def export(work):
    for first in (57, 63, 67, 68):
        with (
            np.load(work / f"tail-{first}.npz") as z,
            (work / f"extra-{first}.npz").open("xb") as fp,
        ):
            np.savez_compressed(
                fp, u=z["u"][first:], progress=z["progress"][first:], stress=z["stress"]
            )


def audit(work, exe):
    ref = json.loads((HERE.parent / "2026-12-20-rc10/turning.json").read_bytes())
    with np.load(work / "baseA.npz") as z:
        q = z["progress"][:, 0]
    cases = {}
    for first in (57, 63, 67, 68):
        src = work / f"extra-{first}.npz"
        with np.load(work / "past-mid.npz") as a, np.load(src) as z:
            data = {k: a[k] for k in a.files}
            for k in ("u", "progress"):
                data[k] = np.concatenate((data[k][:first], z[k]))
            data["stress"] = z["stress"]
            tail = z["progress"][:, 0]
            targets = np.column_stack(
                ((q[first - 2 : -1] + q[first - 1 :]) / 2, q[first - 1 :])
            ).ravel()
            require(len(tail) > 0, "missing tail")
            np.testing.assert_array_equal(tail, targets[: len(tail)])
        with TemporaryDirectory() as temp:
            path = Path(temp) / f"tail-{first}.npz"
            np.savez_compressed(path, **data)
            item, _ = inspect(path, exe, 135, 16, ref["mesh"], ordered=True)
        cases[str(first)] = {
            "sha256": hashlib.sha256(src.read_bytes()).hexdigest(),
            "rust": item["rust"],
            "extra": item["history"][first:],
        }
    return cases


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("exe", type=Path)
    p.add_argument("--save", action="store_true")
    a = p.parse_args()
    if a.save:
        export(a.work)
    cases = audit(a.work, a.exe.resolve())
    dest = HERE / "later.json"
    if a.save:
        with dest.open("x", newline="\n") as f:
            json.dump(cases, f, indent=2, allow_nan=False)
            f.write("\n")
    else:
        require(cases == json.loads(dest.read_bytes()), "different checks")
