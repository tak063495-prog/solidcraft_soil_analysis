"""Recompute the path summaries from raw displacement histories."""

import json
import sys
from pathlib import Path

from rotation import check, generate
from slope_audit import audit

# isort: split
from layers import HERE, PRIOR
from limit_proof import inspect

LABELS = {
    "sl1q2s16": "400　固定",
    "sl2q2s16": "1,600　固定",
    "back60": "6,400　固定・3点",
    "four7": "6,400　固定・7点",
    "red1": "400　段階低減",
    "red2": "1,600　段階低減",
    "red2b": "1,600　段階低減・細分",
    "red4": "6,400　段階低減",
    "red4b": "6,400　段階低減・細分",
}


def paths(root, exe, extra):
    items = {}
    for name, label in {**LABELS, **extra}.items():
        folder = HERE / "plane-data" if name.startswith("sl") else root
        result = audit(folder / (name + ".npz"), exe)
        print(name, result["history"][-1], flush=True)
        items[name] = dict(label=label, **result)
    return items


if __name__ == "__main__":
    root, exe = map(Path, sys.argv[1:3])
    if sys.argv[3] == "original":
        proof = PRIOR / "proofs/stress-4-1374.json.gz"
    else:
        proof = root / "proofs" / sys.argv[3]
    report = {
        "static": inspect(proof),
        "rotation": check(generate()),
        "paths": paths(root, exe, dict(item.split("=", 1) for item in sys.argv[4:])),
    }
    (root / "slope.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
