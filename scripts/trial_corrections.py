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
WITNESS = ROOT / "2026-12-20-rc7" / "fields.bin.gz"
DIGEST = "4a76a221ef1cd0a543b9a7262e939ed655af5dea9fa3b8c6dc66b5fe49f75978"
START = 858
END = 876
HEAD = "fe10bf399790d02a2f8c649693d0bc79b54d64e1c597f75416d5e2645c92ef68"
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
    witness, digest_value, last = WITNESS, DIGEST, END
    if end == 877:
        witness = ROOT / "2026-12-20-rc9" / "fields.bin.gz"
        digest_value = (
            "e03bc85636c1b27b2f1d6fe82f7bd6db56db1c9144ab2cb5638fa1692d84a376"
        )
        last = 877
    if end == 878:
        witness = ROOT / "2026-12-20-rc9" / "fields878.bin.gz"
        digest_value = (
            "2ad2c495cda45e84aebab28ae77776a8b908b635e445853991b36e45f08d35d9"
        )
        last = 878
    if end == 880:
        witness = ROOT / "2026-12-20-rc10" / "fields880.bin.gz"
        digest_value = (
            "84d50520be0314a34520645c7dcbdd11059d84223d877843224ea33bc83eee84"
        )
        last = 880
    if end == 881:
        witness = ROOT / "2026-12-20-rc11" / "fields881.bin.gz"
        digest_value = (
            "19187c4a893897ba9916c63e027ed87d727376936455bb17bedc1e8e740bb23e"
        )
        last = 881
    if end == 882:
        witness = ROOT / "2026-12-20-rc12" / "fields882.bin.gz"
        digest_value = (
            "05aef3966cc4bfd03439ce7705f54543a5846dc6c0217ce7569f91e96b4d613d"
        )
        last = 882
    if end == 883:
        witness = ROOT / "2026-12-20-rc13" / "fields883.bin.gz"
        digest_value = (
            "f304c1f3357bb08a3c2b016e5eead2b840f374ce61be2e6e59be88b5f5850890"
        )
        last = 883
    raw = gzip.decompress(witness.read_bytes())
    size = (last - START + 1) * ROW.size
    require(
        len(raw) == 750 + 4 * size
        and hashlib.sha256(raw).hexdigest() == digest_value
        and START <= end <= last,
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
