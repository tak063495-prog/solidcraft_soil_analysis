"""Export or check C-02 displacement differences without the full solver history."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import displacement as d
import numpy as np


def write(base, folder, side, out, records):
    g = d.chain.geometry()
    _, _, u, ids, other, ix, *_ = d.chain.sources(g, side)
    d.chain.check_layout(g, ids, other, ix)
    free = np.isnan(g.constraint)
    ref = d.reference(folder, base, side, ids, other, ix, free, u)
    layers = {}
    for depth in (4, 5, 6):
        key, v = d.saved(base, side, depth, ix, u, free)
        d.require(key == records[str(depth)]["source"], "different reference source")
        layers[f"d{depth}"] = v[d.START - 1 :]
    with out.open("xb") as stream:
        np.savez_compressed(stream, ref=ref, ids=ids, other=other, ix=ix, **layers)


def check(path, side, records):
    with np.load(path, allow_pickle=False) as src:
        ref = src["ref"]
        ids, other, ix = (src[k] for k in ("ids", "other", "ix"))
        d.require(
            ids.shape == other.shape == (25,)
            and ix.shape == (2, 15)
            and min(np.r_[ids, other]) >= 0
            and max(np.r_[ids, other]) < 250
            and len(set(np.r_[ids, other])) == 50
            and set(ix.ravel()) == set(range(25)),
            "wrong face pairing",
        )
        d.require(
            ref.shape == (3327, 750)
            and ref.dtype == np.float64
            and np.isfinite(ref).all(),
            "bad displacement reference",
        )
        for depth in ("4", "5", "6"):
            u = src["d" + depth]
            d.require(
                u.shape == ref.shape and u.dtype == ref.dtype and np.isfinite(u).all(),
                "bad displacement history",
            )
            for i, (v, r, expected) in enumerate(
                zip(u, ref, records[depth]["rows"], strict=True), d.START
            ):
                d.require(
                    d.measure(v, r, ids, other, ix) == expected,
                    f"mismatch at {side}, d{depth}, {i}",
                )
            print(side, depth, len(u), "OK", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    cli.add_argument("--export", type=Path, nargs=2, metavar=("BASE", "SURFACE"))
    a = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    raw = (d.HERE / "displacement.json.gz").read_bytes()
    d.require(
        hashlib.sha256(raw).hexdigest()
        == "94671944e36ac771406641fc1ca2c8febe108d3b4bb07caa754fcff91c2c416a",
        "different displacement record",
    )
    report = json.loads(gzip.decompress(raw))
    for sign in ("plus", "minus"):
        target = a.directory / f"fields-{sign}.npz"
        group = report["sides"][sign]
        if a.export:
            write(*a.export, sign, target, group)
            print(
                target.name, hashlib.sha256(target.read_bytes()).hexdigest(), flush=True
            )
        else:
            pins = json.loads((d.HERE / "fields.json").read_bytes())
            d.require(
                hashlib.sha256(target.read_bytes()).hexdigest() == pins[target.name],
                "different fields",
            )
            check(target, sign, group)
