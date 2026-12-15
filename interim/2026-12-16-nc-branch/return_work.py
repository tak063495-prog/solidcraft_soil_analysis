"""Resolve the C-01 return dissipation dot product using exact dyadic sums."""

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def split(values):
    """Rows comprise the last reload point followed by all return points."""
    if values.ndim != 3 or values.shape[0] != 3 or values.shape[1] < 2:
        raise ValueError("expected three levels with a common return history")
    fractions = [float(v).as_integer_ratio() for v in values.flat]
    scale = max(den for _, den in fractions)
    field = np.array([n * (scale // d) for n, d in fractions], dtype=object).reshape(
        values.shape
    )
    coarse, fine = np.diff(field, axis=0)
    x, y = coarse[1:], fine[1:]
    u, v = coarse[0], fine[0]
    carry = len(x) * (u * v).sum()
    mixed = int((u * (y - v) + v * (x - u)).sum())
    incremental = int(((x - u) * (y - v)).sum())
    total = int((x * y).sum())
    assert carry + mixed + incremental == total
    a, b = int((x * x).sum()), int((y * y).sum())
    return {
        "power": (scale * scale).bit_length() - 1,
        "coarse_squared": a,
        "fine_squared": b,
        "carried": carry,
        "cross": mixed,
        "return_only": incremental,
        "total": total,
        "cosine": total / math.sqrt(a * b) if a and b else None,
    }


def inspect(root, mode):
    summary = json.loads((HERE / f"c01-{mode}.json").read_bytes())
    report = (root / f"{mode}.json").read_bytes()
    assert hashlib.sha256(report).hexdigest() == summary["source_sha256"]
    trial = json.loads(report)["trial"]
    values = []
    for n in ("256", "512", "1024"):
        data = (root / mode / n / "fields/plastic_dissipation.bin").read_bytes()
        row = trial["levels"][n]
        assert [x["stage"] for x in row["stages"]][-2:] == ["reload", "return"]
        info = row["fields"]["fields"]["plastic_dissipation"]
        assert info["dtype"] == "<f8" and info["shape"] == [32]
        assert hashlib.sha256(data).hexdigest() == info["sha256"]
        x = np.frombuffer(data, dtype="<f8").reshape(1792, 32)
        values.append(x[-257:])
    result = split(np.array(values))
    stage = trial["fields"]["plastic_dissipation"]["by_stage"]["return"]
    for name in ("coarse", "fine"):
        magnitude = math.sqrt(result[name + "_squared"] / (1 << result["power"]))
        assert math.isclose(magnitude, stage[name + "_norm"], rel_tol=1e-12)
    assert math.isclose(result["cosine"], stage["cosine"], abs_tol=1e-12)
    result["assessment"] = stage
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    rows = {mode: inspect(Path(sys.argv[1]), mode) for mode in sys.argv[3:]}
    Path(sys.argv[2]).write_text(
        json.dumps(rows, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    for name, row in rows.items():
        print(
            name,
            round(row["cosine"], 4),
            [
                round(row[x] * 1e12 / (1 << row["power"]), 2)
                for x in ("carried", "cross", "return_only", "total")
            ],
        )
