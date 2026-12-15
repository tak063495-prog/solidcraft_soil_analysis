"""Enclose d4 and d5 slip differences from d6 over the full first shear ramp."""

import argparse
import hashlib
from pathlib import Path

import numpy as np
from radial_integrals import (
    BANDS,
    BASE,
    HASHES,
    HEADER,
    HERE,
    LAST,
    PREFIX,
    ROOT,
    D,
    U,
    X,
    Y,
    accepted,
    band,
    check_layout,
    digest,
    geometry,
    load,
    pair_inputs,
    require,
    sources,
    write,
)

DEPTHS = (4, 5)
REF = 6
END = 1024
SHEAR = (*BANDS, (LAST + 1, END, 6))
COLUMNS = "quadrature," + HEADER
OUT = ROOT / "duffy-shear.json"


def provenance(side, n):
    """Bind the archived probes and the solver blocks to the same record."""
    folder = HERE / f"duffy-{n}" / side
    audit = load(folder / "audit.json")
    trail = load(ROOT / f"travel-{n}-9.json")
    require(
        trail["shear_depth"] == n
        and trail["depth"] == 9
        and trail["sides"][side]["steps"] == 4156
        and audit["side"] == side
        and digest(folder / "record.json") == audit["record"]
        and digest(folder / "principal.npz") == audit["principal"],
        "mismatched shear archive",
    )
    return {"record": trail["sides"][side]["record"], "principal": audit["principal"]}


def read_path(source, side, n, ix, fixed, original):
    record = source / side / "record.json"
    # The archived copy of the JSON has different whitespace. Verify its
    # decoded contents as well as the original solver record's byte digest.
    require(
        digest(record) == provenance(side, n)["record"]
        and load(record) == load(HERE / f"duffy-{n}" / side / "record.json"),
        "different balanced path",
    )
    u = accepted(source, side, ix, n)["u"]
    require(
        u.shape == (4156, 750)
        and np.array_equal(u[:, fixed], original.reshape(u.shape)[:, fixed]),
        "changed prescribed displacement",
    )
    return u


def pairs(four, five, six, stop):
    g = geometry()
    for side in HASHES:
        clock, _, original, ids, other, ix, *_ = sources(g, side)
        check_layout(g, ids, other, ix)
        require(
            np.array_equal(np.flatnonzero(clock[:, 0] == 1), np.arange(512, END)),
            "wrong shear stage",
        )
        fixed = ~np.isnan(g.constraint)
        require(
            fixed.shape == (750,) and fixed.sum() == 150,
            "wrong prescribed degrees of freedom",
        )
        ref = read_path(six, side, REF, ix, fixed, original)
        for n, folder in zip(DEPTHS, (four, five), strict=True):
            if stop.exists():
                raise InterruptedError("stop before another path")
            u = read_path(folder, side, n, ix, fixed, original)
            yield (
                side,
                n,
                (
                    g,
                    clock,
                    ids,
                    other,
                    ix,
                    u,
                    ref,
                    (HERE / f"duffy-{n}", HERE / f"duffy-{REF}"),
                    side,
                ),
            )


def metadata():
    return {
        "axes": [X, Y, D],
        "units_per_metre": U,
        "coarse_depth": BASE,
        "zero_prefix": PREFIX,
        "reference": REF,
        "paths": {
            side: {str(n): provenance(side, n) for n in (*DEPTHS, REF)}
            for side in HASHES
        },
    }


def run(four, five, six, work, output, check):
    target = output.with_suffix(".csv")
    require(
        output.suffix == ".json"
        and (check or not (output.exists() or target.exists())),
        "invalid output",
    )
    stop = work / "stop"
    result = metadata()
    result["bands"] = {side: {} for side in HASHES}
    lines = [COLUMNS]
    for side, n, args in pairs(four, five, six, stop):
        frames, probes = pair_inputs(*args, END, stop)
        info = []
        for first, last, depth in SHEAR:
            rows, part = band(
                frames, probes, args[0].positions[:, :2], first, last, depth, stop
            )
            info.append(part)
            lines.extend(",".join(map(str, (n, side, *row))) for row in rows)
            print(side, n, part, flush=True)
        result["bands"][side][str(n)] = info
        del frames
    raw = ("\n".join(lines) + "\n").encode()
    result["csv"] = hashlib.sha256(raw).hexdigest()
    if check:
        require(raw == target.read_bytes(), "changed shear comparison")
    else:
        with target.open("xb") as file:
            file.write(raw)
    write(result, output, check)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("four", "five", "six", "work"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--output", type=Path, default=OUT)
    cli.add_argument("--check", action="store_true")
    run(**vars(cli.parse_args()))
