"""Recompute earlier contact errors with a common signed current derivative.

C,E represent the immediate derivative at the source step. They can be
bounded using a longer direction history. D,F represent the later response,
and must cover the actual destination. Only the 878 archive is uniform
over earlier destinations. None of the displacements or the archived
force certificates are changed by this independent comparison.
"""

import argparse
import gzip
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc11"))
from history import (
    B,
    c,
    db,
    history_ratio,
    np,
    records,
    require,
    shared_direction,
    up,
    verified,
)

NAMES = {878: "tail", 879: "dest879", 880: "dest880", 881: "mid881", 882: "mid882"}


def load(work, side, step):
    path = work / f"{NAMES[step]}{side}.json.gz"
    raw = gzip.decompress(path.read_bytes())
    op = json.loads(raw)
    pre = c.load(records(step)[0])
    proof = verified(pre, step)[side]["feedback"]
    require(
        op["side"] == side
        and op["last"] == step
        and op["prior"] == proof["prior"] == db.fixed_prefix(step)
        and op.get("target_only", False) is (step > 878)
        and op.get("centered", False) is (step >= 881)
        and hashlib.sha256(raw).hexdigest() == proof["operators"]
    )
    return op, proof


def pair(current, future, i, j):
    require(
        current.get("centered") is True
        and current["last"] > i
        and i < j <= future["last"]
        and current["side"] == future["side"]
        and (j == future["last"] or not future.get("target_only", False))
    )
    return current["items"][str(i)][:2] + future["items"][str(i)][2:]


def revisit(work, side):
    f, q = c.integers(c.geometry().load)
    scale = Fraction(f @ f, q * q)
    evidence = {j: load(work, side, j) for j in NAMES}
    current, source = evidence[882]
    files = db.prior_files(882)
    hist = {
        j: c.load(files.get(j, c.output(j)))["sides"][side] for j in range(831, 882)
    }
    gains = {}
    fresh = {}
    rows = []
    for j in range(865, 883):
        future, _ = evidence[max(j, 878)]
        rates = c.load(records(j)[0])["sides"][side]["factors_ppb"]
        prior = np.zeros(25, object)
        total = np.zeros(25, object)
        for i in range(831, j):
            row = hist[i]
            out = np.asarray(row["outgoing"], object)
            rate = max(rates[:2]) if i == 831 else rates[i - 830]
            require(0 <= rate < B and np.all(out >= prior))
            absolute = rate * (out - prior)
            prior = out
            if i < 846:
                total += absolute
                continue
            center = np.asarray(row["load_bounds"]["center"], object)
            key = future["last"], i
            if key not in gains:
                load_i = fresh[i] if i >= 865 else np.asarray(row["incoming"], object)
                loads = load_i + row.get("shift_force", 0)
                square = row["after"]["radius_upper"] ** 2 * scale / 2
                gains[key] = shared_direction(
                    pair(current, future, i, j), loads, center, square
                )
            term = rate * center + gains[key]
            total += np.minimum(term, absolute) if i < 864 else term
        new = up(total, B)
        if j == 882:
            old = source
        else:
            old = source["checks"][j - 865]
            require(old["step"] == j and old["baseline"] == hist[j]["incoming"])
        base = np.asarray(old["incoming"], object)
        fresh[j] = np.minimum(base, new)
        require(min(fresh[j]) >= 0)
        before = history_ratio(base, scale)
        after = history_ratio(fresh[j], scale)
        require(0 <= after <= before)
        print(side, j, before, after, flush=True)
        rows.append(
            {"step": j, "before": before, "after": after, "incoming": fresh[j].tolist()}
        )
    return {"side": side, "prior": source["prior"], "steps": rows}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    doc = revisit(args.work, args.side)
    if args.out:
        with args.out.open("x", newline="\n") as fp:
            json.dump(doc, fp, indent=2, allow_nan=False)
            fp.write("\n")
    else:
        require(doc == c.load(HERE / f"prefix-{args.side}.json"))
