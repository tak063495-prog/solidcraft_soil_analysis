"""Check the force boxes again with a separate operator for future updates."""

import gzip
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

from tail import HERE, SCALE, B, c, db, np, up

# isort: split
from chain_bounds import history_ratio
from paired_inverse import compare, norms, suggest
from products import unit_response
from slip_transfer import ceil_root


def box_gain(parts, prior, center, square):
    # x = H + Q + b + (C+E)x is the combined paired force.
    # Only b is attenuated as an absolute slip integral. For x integrate
    # the transported derivative D+F before taking block norms.
    C, E, D, F = [np.array(m, object) for m in parts]
    # products.initial stores the local output coordinate last. Our
    # Bernstein integrands stack the two output rows before the inputs.
    # Undo the within-pair transpose on both exported operators. Scalar
    # spectral error bounds are unchanged by this permutation.
    C, D = [
        m.reshape(25, 2, 25, 2).transpose(0, 3, 2, 1).reshape(50, 50) for m in (C, D)
    ]
    eye = np.eye(50, dtype=int).astype(object) * SCALE

    def loads(weights):
        ball = np.array([ceil_root(square * (v @ v)) for v in weights], object)
        return weights @ (prior + center) + ball

    results = []
    for sign in (1, -1):
        A = eye - sign * C
        P = suggest(A)
        op, left = compare(sign * C, E, P)
        rhs = up(loads(left), SCALE)
        x = unit_response(op, rhs)
        if x is None or np.any(SCALE * x < op @ x + SCALE * rhs):
            raise ValueError("no verified enclosure")
        # D x = D P (H+Q+b) + [D(I-P A) + D P E] x.
        direct = norms(D @ P)
        rem = norms(D @ (SCALE * eye - P @ A)) + direct @ E + F * SCALE**2
        bound = up(B * (SCALE * loads(direct) + rem @ x), SCALE**3)
        results.append(np.minimum(bound, up(B * ((norms(D) + F) @ x), SCALE)))
    return np.maximum(*results)


def replay(w, archive, side):
    f, q = c.integers(c.geometry().load)
    scale = Fraction(f @ f, q * q)
    raw = gzip.decompress((w / f"tail{side}.json.gz").read_bytes())
    ops = json.loads(raw)
    checks = {
        (a["step"], a["side"]): a["sha256"]
        for a in c.load(HERE.parent / "2026-12-20-rc8/transfer.json")
    }
    if (
        ops.get("target_only", False)
        or ops["last"] != 878
        or ops["side"] != side
        or ops["prior"] != db.fixed_prefix(878)
    ):
        raise ValueError("wrong derivative chain")
    files = db.prior_files(878)
    hist = {
        j: c.load(files.get(j, c.output(j)))["sides"][side] for j in range(831, 878)
    }
    terms = {}
    report = []
    carry = None
    for j in range(846, 879):
        if j >= 865:
            source = (
                archive / f"abs{j}{side}.json"
                if j < 878
                else w / f"prefix878{side}.json"
            )
            old = c.load(source)
            if j < 878 and c.digest(source) != checks[j, side]:
                raise ValueError("changed absolute prefix")
            pre = c.load(c.output(j).with_name(f"transport-{j}.json"))
            rates = old["rates"]
            if (
                old["prior"] != pre["prior"]
                or pre["prior"] != db.fixed_prefix(j)
                or old["side"] != side
                or old["step"] != j
                or not all(
                    type(v) is int and 0 <= v <= x
                    for v, x in zip(
                        rates, pre["sides"][side]["factors_ppb"], strict=True
                    )
                )
            ):
                raise ValueError("different sector rates")
            table = []
            total = np.zeros(25, object)
            prev = np.zeros(25, object)
            for i in range(831, j):
                now = np.asarray(hist[i]["outgoing"], object)
                rate = max(rates[:2]) if i == 831 else rates[i - 830]
                if i < 846:
                    scaled = rate * (now - prev)
                else:
                    center = hist[i]["load_bounds"]["center"]
                    term = {
                        "step": i,
                        "original": (now - prev).tolist(),
                        "center": center,
                        "transferred": terms[i].tolist(),
                    }
                    scaled = rate * np.asarray(center, object) + terms[i]
                    if i < 864:
                        early = old["terms"][i - 846]
                        if early["step"] != i or early["original"] != term["original"]:
                            raise ValueError("wrong history")
                        term["absolute"] = early["previous_scaled"]
                        scaled = np.minimum(scaled, term["absolute"])
                    table.append(dict(**term, scaled=scaled.tolist()))
                total += scaled
                prev = now
            carry = up(total, B)
            original = np.asarray(
                hist[j]["incoming"] if j < 878 else pre["sides"][side]["incoming"],
                object,
            )
            if min(carry) < 0 or np.any(carry > original):
                raise ValueError(("history exceeds verified bound", j))
            ratio = max(carry / original)
            print(
                side,
                j,
                round(ratio, 5),
                history_ratio(carry, scale),
                history_ratio(original, scale),
                flush=True,
            )
            report.append(
                {
                    "step": j,
                    "upper": history_ratio(carry, scale),
                    "incoming": carry.tolist(),
                    "baseline": original.tolist(),
                }
            )
        if j == 878:
            break
        row = hist[j]
        prior = np.asarray(row["incoming"], object) if carry is None else carry
        prior = prior + row.get("shift_force", 0)
        square = row["after"]["radius_upper"] ** 2 * scale / 2
        center = np.asarray(row["load_bounds"]["center"], object)
        terms[j] = box_gain(ops["items"][str(j)], prior, center, square)
    return {
        "method": "transported_jacobian",
        "operators": hashlib.sha256(raw).hexdigest(),
        "side": side,
        "step": j,
        "prior": ops["prior"],
        "terms": table,
        "checks": report[:-1],
        "rates": rates,
        "original": old["original"],
        "incoming": carry.tolist(),
        "history_upper": history_ratio(carry, scale),
    }


if __name__ == "__main__":
    w, archive, side = sys.argv[1:]
    result = replay(Path(w), Path(archive), side)
    (Path(w) / f"fb878{side}.json").write_text(
        json.dumps(result, indent=2) + "\n", newline="\n"
    )
