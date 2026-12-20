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
    saved = chain_balance.load(HERE.parent / "2026-12-20-rc8" / f"shift-{side}.json")
    fields[877 - 858, free] = saved["field"]
    if hashlib.sha256(fields[877 - 858].tobytes()).hexdigest() != saved["sha256"]:
        raise ValueError("shifted field")
    old = chain_balance.load(HERE.parent / "2026-12-20-rc10" / f"shift-{side}.json")
    fields[880 - 858, free] = old["field"]
    if hashlib.sha256(fields[880 - 858].tobytes()).hexdigest() != old["sha256"]:
        raise ValueError("wrong previous field")
    last = chain_balance.load(HERE / f"shift-{side}.json")
    fields[881 - 858, free] = last["field"]
    if hashlib.sha256(fields[881 - 858].tobytes()).hexdigest() != last["sha256"]:
        raise ValueError("wrong terminal field")


def extract(folder):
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
                points = field[858 - 830 : 882 - 830].astype("<f8")
                if k == "ref":
                    corrected(side, points, free)
                blocks.append(points.tobytes())
    return b"".join(blocks)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    data = extract(args.folder)
    if args.out:
        with args.out.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    elif data != gzip.decompress((HERE / "fields881.bin.gz").read_bytes()):
        raise ValueError("different displacement witness")
    print(len(data), hashlib.sha256(data).hexdigest())
