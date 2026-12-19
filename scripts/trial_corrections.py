"""Portable exact recheck of C-02 corrections. This does not re-integrate the contact law."""

import gzip
import hashlib
import json
import math
import struct
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "interim"
CONTACT = ROOT / "2026-12-12-contact-trace" / "contact-travel"
WITNESS = ROOT / "2026-12-20-rc5" / "fields.bin.gz"
DIGEST = "13266eff3c09834215442425f2b707d2bb804016489a1141e7e9c8d59ffaeeb2"
START = 858
END = 874
HEAD = "e8e8a35a49b99eb1891b2578941c0a6031ea9a0d97843ae8df4c190453cf6046"
UNIT = 10**18
ROW = struct.Struct("<750d")


def require(test, message):
    if not test:
        raise ValueError(message)


def check_vector(a, b, free, path, roundoff):
    ticks = path["correction"]
    require(
        len(ticks) == 600 and all(type(v) is int for v in ticks),
        "invalid integer corrections",
    )
    movement = Fraction(0)
    error = 0.0
    j = 0
    for x, y, active in zip(a, b, free, strict=True):
        require(math.isfinite(x) and math.isfinite(y), "invalid field")
        if not active:
            require(x == y, "changed constraint")
            continue
        original = Fraction(x)
        tick = round((Fraction(y) - original) * UNIT)
        require(ticks[j] == tick, "different correction")
        j += 1
        z = float(original + Fraction(tick, UNIT))
        movement = max(movement, abs(Fraction(z) - original))
        error = max(error, abs(z - y))
    require(
        j == 600
        and error == roundoff
        and error < 1e-18
        and math.ceil(movement * UNIT) == path["change_upper"],
        "different displacement bound",
    )
    return j


def audit(expected, *, end=END, history=None):
    raw = gzip.decompress(WITNESS.read_bytes())
    size = (END - START + 1) * ROW.size
    require(
        len(raw) == 750 + 4 * size
        and hashlib.sha256(raw).hexdigest() == DIGEST
        and START <= end <= END,
        "different displacement evidence",
    )
    free = raw[:750]
    require(set(free) == {0, 1} and sum(free) == 600, "bad constraint mask")

    def digest(blob):
        return hashlib.sha256(blob).hexdigest()

    def data(name):
        return (CONTACT / name).read_bytes().replace(b"\r\n", b"\n")

    prior = digest(data("refined-857.json"))
    rows = []
    count = 0
    for k in range(START, end + 1):
        record = data(f"fixed-{k}.json")
        proof = json.loads(record)
        require(
            proof["prior"] == prior
            and proof["step"] == k
            and proof["units"] == UNIT
            and set(proof["sides"]) == {"plus", "minus"},
            "broken correction chain",
        )
        for i, side in enumerate(("plus", "minus")):
            path = proof["sides"][side]
            result = path["after"]
            require(
                path["fixed_correction"] is True
                and result["status"] == "below"
                and 0 <= result["history_upper"] <= result["upper"] < 10**8
                and 0 <= path["factor_ppb"] < 10**9
                and 0 < path["corrected_error_upper"] <= 10**9 - path["change_upper"],
                "failed contact bound",
            )
            require(
                result["history_upper"] == path["transport"]["history_upper"],
                "wrong history bound",
            )
            rows.append(
                {
                    "step": k,
                    "side": side,
                    "history": result["history_upper"],
                    "local": result["upper"] - result["history_upper"],
                    "total": result["upper"],
                    "rate": path["factor_ppb"],
                    "error": path["corrected_error_upper"],
                }
            )
            offset = 750 + 2 * i * size + (k - START) * ROW.size
            ref = raw[offset + size : offset + size + ROW.size]
            require(digest(ref) == proof["input_sha256"][side], "different candidate")
            count += check_vector(
                ROW.unpack_from(raw, offset),
                ROW.unpack(ref),
                free,
                path,
                proof["roundoff_m"][side],
            )
        prior = digest(record)
    require(prior == expected, "different terminal proof")
    if history is not None:
        history.extend(rows)
    return count


if __name__ == "__main__":
    print(
        audit(HEAD),
        "integer components checked",
    )
