"""Reassess only the 856 residual using the projected history terms."""

import argparse
import json
from fractions import Fraction
from pathlib import Path

import chain_balance as c
import direction_balance as db
import numpy as np
import sliding_transport as st
from chain_bounds import history_ratio, up
from face_equilibrium import LIMIT
from transport_response import B

STEP = 856
PRE = c.output(STEP).with_name("transport-856.json")
HEAD = "724fd43267cde2a77803f587425365222069bba66f5e87336dc810beb172bcd4"
PRE_HASH = "622b4be3ded6a632fffa666635dd836c8c2504d8113647caa22043c8375b1174"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def envelope(proof, pre, rows, scale, *, step=STEP, head=HEAD):
    require(
        proof["step"] == step
        and proof["prior"] == head
        and len(rows) == step - 831
        and proof["original"] == pre["history_upper"],
        "wrong history",
    )
    weights = pre["factors_ppb"]
    original = st.propagate(rows, weights)
    require(
        original.tolist() == pre["incoming"]
        and history_ratio(original, scale) == proof["original"],
        "incoming mismatch",
    )
    # Signed-history records carry an independently certified refinement
    # of the baseline rates. Retain the original comparison above.
    if "rates" in proof:
        refined = proof["rates"]
        require(
            step >= 864
            and len(refined) == len(weights)
            and all(
                type(x) is int and 0 <= x <= y
                for x, y in zip(refined, weights, strict=True)
            ),
            "inconsistent refined rates",
        )
        weights = refined
    transported = step >= 878
    if transported:
        require(
            proof.get("method") == "transported_jacobian"
            and len(proof["operators"]) == 64
            and proof.get("target_only", False) is (step >= 879)
            and proof.get("centered", False) is (step >= 881)
            and "rates" in proof,
            "missing transported derivative",
        )
    total = np.zeros(25, object)
    iterator = iter(proof["terms"])
    for j, (value, rate) in enumerate(
        zip(
            np.diff(np.array(rows, object), axis=0, prepend=np.zeros((1, 25), object)),
            [max(weights[:2]), *weights[2:]],
            strict=True,
        ),
        831,
    ):
        if j < 846:
            total += value * rate
            continue
        term = next(iterator, None)
        require(
            term is not None
            and term["step"] == j
            and term["original"] == value.tolist(),
            "contribution mismatch",
        )
        if transported:
            # Do not clip by rate * value for a signed endpoint. The bound
            # on the transported paired forces is independent of value.
            b, z = term["center"], term["transferred"]
            require(
                len(b) == len(z) == 25
                and all(type(v) is int and v >= 0 for v in b + z),
                "invalid transported block",
            )
            bound = [rate * x + y for x, y in zip(b, z, strict=True)]
            if j < 864:
                early = term["absolute"]
                require(
                    len(early) == 25
                    and all(
                        type(v) is int and 0 <= v <= rate * w
                        for v, w in zip(early, value, strict=True)
                    ),
                    "invalid absolute prefix",
                )
                bound = [min(u, v) for u, v in zip(bound, early, strict=True)]
            require(bound == term["scaled"], "incorrect transported contribution")
            total += bound
            continue
        for key, mult in (("refined", 1), ("scaled", rate)):
            bound = term[key]
            require(
                len(bound) == 25
                and all(
                    type(v) is int and 0 <= v <= mult * w
                    for v, w in zip(bound, value, strict=True)
                ),
                "invalid contribution",
            )
        if "rates" in proof or (step >= 873 and j >= (846 if step >= 876 else 861)):
            require(
                type(term["factor_ppb"]) is int and 0 <= term["factor_ppb"] < B,
                "unverified feedback contraction",
            )
            for key in ("response", "previous_scaled", "candidate_scaled"):
                require(
                    len(term[key]) == 25
                    and all(type(v) is int and v >= 0 for v in term[key]),
                    "invalid preconditioned contribution",
                )
            require(
                term["scaled"]
                == [
                    min(x, y)
                    for x, y in zip(
                        term["previous_scaled"], term["candidate_scaled"], strict=True
                    )
                ],
                "different feedback comparison",
            )
        total += term["scaled"]
    require(next(iterator, None) is None, "extra term")
    new = up(total, B)
    require(
        new.tolist() == proof["incoming"] and np.all(new <= original), "different sum"
    )
    upper = history_ratio(new, scale)
    require(upper == proof["history_upper"] < proof["original"], "no improvement")
    return upper


def reassess(raw, proofs):
    require(c.digest(c.output(STEP)) == db.RAW_856, "different raw record")
    require(
        c.digest(PRE) == PRE_HASH and c.digest(c.output(855)) == HEAD, "changed prefix"
    )
    prefix = c.load(PRE)
    require(
        raw == c.load(c.output(STEP))
        and raw["step"] == STEP
        and raw["prior"] == HEAD
        and raw["units"] == c.ATTO,
        "different candidate",
    )
    f, q = c.integers(c.geometry().load)
    scale = Fraction(f @ f, q * q)
    files = db.prior_files(STEP)
    rows = [c.load(files.get(j, c.output(j))) for j in range(831, STEP)]
    sides = {}
    require(set(proofs) == set(raw["sides"]) == {"plus", "minus"}, "missing direction")
    for side, proof in proofs.items():
        data = raw["sides"][side]
        pre = prefix["sides"][side]
        before = data["after"]
        require(
            proof["side"] == side
            and data["transport"] == pre
            and data["incoming"] == pre["incoming"],
            "inconsistent carry",
        )
        require(
            before["status"] == "unresolved"
            and before["history_upper"] == pre["history_upper"],
            "unexpected input",
        )
        h = envelope(proof, pre, [v["sides"][side]["outgoing"] for v in rows], scale)
        center, radius = before["center_floor"], before["radius_upper"]
        upper = center + 1 + radius + h
        require(
            upper < c.ATTO * LIMIT and upper < before["mixed_upper"],
            "not yet certified",
        )
        # The old mixed estimate remains valid on this smaller input set.
        after = {
            **before,
            "lower": max(0, center - radius - h),
            "upper": upper,
            "sum_upper": upper,
            "history_upper": h,
            "status": "below",
        }
        sides[side] = {**data, "after": after, "feedback": proof}
    return {
        **raw,
        "sides": sides,
        "reference": c.digest(c.output(STEP)),
        "history_check": "projected_feedback",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    proof = {
        s: json.loads((args.folder / f"fb{s}.json").read_bytes())
        for s in ("plus", "minus")
    }
    result = reassess(c.load(c.output(STEP)), proof)
    file = db.REFINED_856
    if args.check:
        require(
            c.digest(file) == db.REFINED_856_HASH and result == c.load(file),
            "changed proof",
        )
    else:
        with file.open("x", encoding="utf8", newline="\n") as stream:
            json.dump(result, stream, indent=2, sort_keys=True)
            stream.write("\n")
    print(result["reference"], c.digest(file))
    for s, r in result["sides"].items():
        print(s, r["after"]["upper"])
