"""Record complete patch results before the contact-box iteration."""

import hashlib
import json

import numpy as np
from branch_integral import integrate


def fingerprint(path, level, end, kwargs):
    h = hashlib.sha256()
    for item in (path, kwargs["indices"]):
        v = np.ascontiguousarray(item, dtype="<i8")
        h.update(str(v.shape).encode())
        h.update(v.tobytes())
    h.update(f"{level} {end} {kwargs.get('compare', False)}".encode())
    return h.hexdigest()


def record(exe, path, level, end, *, dest, **kw):
    result = integrate(exe, path, level, end, **kw)

    def convert(v):
        if isinstance(v, np.ndarray):
            return v.tolist()
        if isinstance(v, np.integer):
            return int(v)
        if hasattr(v, "denominator"):
            return {"num": v.numerator, "den": v.denominator}
        raise TypeError(type(v))

    with dest.with_suffix(f".depth-{level}.json").open(
        "x", encoding="utf8", newline="\n"
    ) as f:
        json.dump(
            {
                "inputs": fingerprint(path, level, end, kw),
                "result": result,
                "witness": kw.get("witness"),
            },
            f,
            default=convert,
        )
        f.write("\n")
    return result


# The fast replay checks both the archived bytes and the entire current
# integration input, including every corrected control and both face maps.
PINS = {
    (
        864,
        "plus",
        9,
    ): "c80fe5100e94450427c14f96bdb0ce8db68b5726c46479784e0041882f8dbba7",
    (
        864,
        "plus",
        15,
    ): "8ab5fb0ab7b34ae5aede8732698ebba4687cc01bf9a59b73433dd62cccce61db",
    (
        864,
        "minus",
        9,
    ): "365fbada4bc4c305939b4720863cdf6cdc17fef9e684860d503de8b549a91eee",
    (
        864,
        "minus",
        15,
    ): "93f6b10792e233e83ad96456ff5a7c208c8336e467f200d82ff3fb5bd2d5049e",
    (
        863,
        "plus",
        9,
    ): "709765e846557b39ea2217b5bd0a882cbbed279b94601c2499364b46a6793438",
    (
        863,
        "plus",
        15,
    ): "c7cd31292f1be77d5c071274cc9d465ab746b5e761023be2a44cf19a285e25d5",
    (
        863,
        "minus",
        9,
    ): "6f4c21dbf0a38eb7ebb20c61dfd9c43a698f946549d002814c504e47d71b1824",
    (
        863,
        "minus",
        15,
    ): "e5697a8231e6bb57990f5c2d18862bfea9cbe7faf8a4a646e2d4b423af7f2ae8",
    (
        862,
        "plus",
        9,
    ): "fa34bca8e5e033150fb44f9ee15f944315d97f0e810cbbf0cd529e27f8caf078",
    (
        862,
        "plus",
        15,
    ): "48958d2bcf0005b5085c27f6ccf1a1f8e842150845d5bb37104898cc649f5b00",
    (
        862,
        "minus",
        9,
    ): "0643554e7244ac1e91de8f177a26e19199e57e4636c0a5d81632383127188750",
    (
        862,
        "minus",
        15,
    ): "175aa4c896501b27d2556d0e0253f7be43549b92b0efead907251b30b7d92ba0",
}


def replay(exe, path, level, end, *, folder, step, side, **kw):
    from fractions import Fraction

    data = (folder / f"ep{step}{side}.depth-{level}.json").read_bytes()
    if hashlib.sha256(data).hexdigest() != PINS.get((step, side, level)):
        raise ValueError("unverified integration")

    def restore(obj):
        if set(obj) == {"num", "den"}:
            return Fraction(obj["num"], obj["den"])
        return obj

    stored = json.loads(data, object_hook=restore)
    fine = level == 15
    if (
        not kw.get("gram")
        or not kw.get("extended")
        or kw.get("compare", False) != fine
        or kw.get("depth", 4) != (5 if fine else 4)
        or kw.get("adaptive") is not None
        or stored["inputs"] != fingerprint(path, level, end, kw)
    ):
        raise ValueError("different patch input")
    raw, bounds = stored["result"]
    if fine:
        if kw.get("witness") != []:
            raise ValueError("missing quadrature witness")
        ((parts, scale),) = stored["witness"]
        kw["witness"].append(([(e, np.asarray(h, object)) for e, h in parts], scale))
    return [(n, e, np.asarray(x, object)) for n, e, x in raw], bounds
