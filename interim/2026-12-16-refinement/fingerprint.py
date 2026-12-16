"""Stream the solver's pretty JSON. Only mask elapsed_seconds values."""

import hashlib
import json
import re
import sys
from pathlib import Path

TIME = re.compile(
    rb'(?m)^( +"elapsed_seconds": )(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?(,?)$'
)


def fingerprint(path):
    raw, numeric = hashlib.sha256(), hashlib.sha256()
    count = 0
    with path.open("rb") as f:
        while chunk := f.read(1 << 20):
            chunk += f.readline()
            raw.update(chunk)
            if b'"elapsed_seconds"' in chunk:
                parsed, n = TIME.subn(rb"\g<1>0\2", chunk)
                if chunk.count(b'"elapsed_seconds"') != n:
                    raise ValueError("unrecognized solver timing")
                count += n
                numeric.update(parsed)
            else:
                numeric.update(chunk)
    if count == 0:
        raise ValueError("missing timing data")
    return {
        "artifact_sha256": raw.hexdigest(),
        "numerical_sha256": numeric.hexdigest(),
        "timings": count,
    }


def collect(root, old, prior):
    base = Path(__file__).with_name("data")
    cases = json.loads((base / "cells.json").read_bytes())["results"]
    paths = {
        "192": old / "z3-7-12_1",
        "old": old / "z3-7-12_2",
        "2592": prior / "inward-2-3",
    }
    report = {}
    for name, case in cases.items():
        item = fingerprint(paths.get(name, root / name) / "result.json")
        if item["artifact_sha256"] != case["artifact"]:
            raise ValueError(name)
        report[name] = item
        print(name, item["timings"], flush=True)
    return report


if __name__ == "__main__":
    root, old, prior, dest = map(Path, sys.argv[1:])
    with dest.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(collect(root, old, prior), stream, indent=2)
        stream.write("\n")
