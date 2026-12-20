"""Extract a small displacement witness from the verified 2.1 archive."""

import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-12-contact-trace"))
import chain_balance


def corrected(side, fields, free):
    for step, version in ((877, 8), (880, 10), (881, 11), (882, 12), (883, 13)):
        i = step - 858
        if i >= len(fields):
            break
        src = HERE.parent / f"2026-12-20-rc{version}" / f"shift-{side}.json"
        saved = chain_balance.load(src)
        fields[i, free] = saved["field"]
        if (
            saved["side"] != side
            or hashlib.sha256(fields[i].tobytes()).hexdigest() != saved["sha256"]
        ):
            raise ValueError(f"wrong field at {step}")


def extract(folder, step=881):
    if step not in (881, 882, 883):
        raise ValueError("unsupported endpoint")
    pins = json.loads((HERE.parent / "2026-12-17-rc" / "fields.json").read_bytes())
    free = np.isnan(chain_balance.geometry().constraint)
    if free.shape != (750,) or free.sum() != 600:
        raise ValueError("wrong constraints")
    blocks = [free.tobytes()]
    for side in ("plus", "minus"):
        key = f"fields-{side}.npz"
        src = folder / key
        if hashlib.sha256(src.read_bytes()).hexdigest() != pins[key]:
            raise ValueError("changed displacement archive")
        with np.load(src, allow_pickle=False) as history:
            for k in ("d6", "ref"):
                field = history[k]
                if field.shape != (3327, 750) or field.dtype != np.float64:
                    raise ValueError("unexpected field")
                points = field[858 - 830 : step + 1 - 830].astype("<f8")
                if k == "ref":
                    corrected(side, points, free)
                blocks.append(points.tobytes())
    return b"".join(blocks)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--out", type=Path)
    cli.add_argument("--step", type=int, choices=(881, 882, 883), default=881)
    args = cli.parse_args()
    home = HERE.parent / f"2026-12-20-rc{args.step - 870}"
    data = extract(args.folder, args.step)
    if args.out:
        with args.out.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    elif data != gzip.decompress((home / f"fields{args.step}.bin.gz").read_bytes()):
        raise ValueError("different displacement witness")
    print(len(data), hashlib.sha256(data).hexdigest())
