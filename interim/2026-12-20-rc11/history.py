"""Certify the actual target instead of bounding all possible future prefixes.

At steps up to 877 we reuse the 650 checked bounds in the pinned 878
certificate. Later steps use their own accepted incoming vectors. Nothing
from the final-only derivative is used in an earlier force enclosure.
"""

import argparse
import gzip
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc9"))
from verify_tail import B, box_gain, c, db, history_ratio, np, up

# isort: split
from dual import box_gain as shared_direction
from feedback_857 import records, verified


def require(ok):
    if not ok:
        raise ValueError("invalid target transport")


def previous(hist, side, step, scale):
    source = verified(c.load(records(878)[0]), 878)[side]["feedback"]
    checks = list(source["checks"])
    for j in range(878, step):
        prior = hist[j]["incoming"]
        bound = history_ratio(np.asarray(prior, object), scale)
        require(bound == hist[j]["after"]["history_upper"])
        checks.append({"step": j, "baseline": prior, "incoming": prior, "upper": bound})
    require(len(checks) == step - 865)
    for j, chk in enumerate(checks, 865):
        require(chk["step"] == j and chk["baseline"] == hist[j]["incoming"])
    if step >= 883:
        # Re-tighten the input disks before applying the 883-only derivative.
        # These bounds use no later equilibrium or displacement.
        path = HERE.parent / "2026-12-20-rc12" / f"prefix-{side}.json"
        pins = {
            "plus": "c9799c09351f98e18e8946f81c98546c9b2c05a1d196f9b16f4376a7ae566cf2",
            "minus": "9bcff3cc749fe7627928e2990db04e5d8ef11aa3d48f01af3eec16299f73d3fc",
        }
        require(c.digest(path) == pins[side])
        doc = c.load(path)
        require(doc["side"] == side and doc["prior"] == db.fixed_prefix(882))
        for chk, item in zip(checks[:18], doc["steps"], strict=True):
            vec = np.asarray(item["incoming"], object)
            require(
                item["step"] == chk["step"]
                and item["before"] == chk["upper"]
                and min(vec) >= 0
                and np.all(vec <= chk["incoming"])
                and history_ratio(vec, scale) == item["after"] <= item["before"]
            )
            chk.update(upper=item["after"], incoming=vec.tolist())
    if step == 884:
        path = HERE.parent / "2026-12-20-rc13" / f"joint-{side}.json"
        pins = {
            "plus": "5e56480cfd930e7666fa5b1aaec711011310a26fbae2718990d74320ce72bc48",
            "minus": "0248e2e3a6b0ff756464e3d9540fdb0988e056dda1e2565860a96b0b41c3ffc0",
        }
        require(c.digest(path) == pins[side])
        doc = c.load(path)
        vec = np.asarray(doc["incoming"], object)
        last = checks[-1]
        require(
            doc["side"] == side
            and last["step"] == 883
            and doc["before"] == last["upper"]
            and len(vec) == 25
            and min(vec) >= 0
            and np.all(vec <= last["incoming"])
            and history_ratio(vec, scale) == doc["after"] <= doc["before"]
        )
        last.update(upper=doc["after"], incoming=vec.tolist())
    return checks


def integrate(work, step, side, *, baseline=False, refined=None):
    f, q = c.integers(c.geometry().load)
    scale = Fraction(f @ f, q * q)
    if step == 884:
        require(not baseline and refined is None)
        sys.path.insert(0, str(HERE.parent / "2026-12-20-rc13"))
        from joint import gain

        refined = gain
    name = ("dest" if baseline else "mid") + str(step)
    raw = gzip.decompress((work / f"{name}{side}.json.gz").read_bytes())
    ops = json.loads(raw)
    pre = c.load(c.output(step).with_name(f"transport-{step}.json"))
    require(
        step in (881, 882, 883, 884)
        and pre["step"] == ops["last"] == step
        and ops["side"] == side
        and ops.get("target_only") is True
        and ops.get("centered", False) is (not baseline)
        and ops["prior"] == pre["prior"] == db.fixed_prefix(step)
    )
    sector = pre["sides"][side]
    rates = sector["factors_ppb"]
    files = db.prior_files(step)
    hist = {
        j: c.load(files.get(j, c.output(j)))["sides"][side] for j in range(831, step)
    }
    checks = previous(hist, side, step, scale)
    last = np.zeros(25, object)
    total = np.zeros(25, object)
    table = []
    for j, row in hist.items():
        outgoing = np.asarray(row["outgoing"], object)
        added = outgoing - last
        last = outgoing
        rate = max(rates[:2]) if j == 831 else rates[j - 830]
        require(min(added) >= 0 and 0 <= rate < B)
        if j < 846:
            total += rate * added
            continue
        prior = row["incoming"] if j < 865 else checks[j - 865]["incoming"]
        loads = np.asarray(prior, object) + row.get("shift_force", 0)
        center = np.asarray(row["load_bounds"]["center"], object)
        square = row["after"]["radius_upper"] ** 2 * scale / 2
        delta = (refined or (box_gain if baseline else shared_direction))(
            ops["items"][str(j)], loads, center, square
        )
        require(min(delta) >= 0)
        term = {
            "step": j,
            "original": added.tolist(),
            "center": center.tolist(),
            "transferred": delta.tolist(),
        }
        scaled = rate * center + delta
        if j < 864:
            # Only pre-864 endpoints used entirely unsigned quadrature.
            term["absolute"] = (rate * added).tolist()
            scaled = np.minimum(scaled, term["absolute"])
        total += scaled
        table.append({**term, "scaled": scaled.tolist()})
    incoming = up(total, B)
    require(min(incoming) >= 0 and np.all(incoming <= sector["incoming"]))
    return {
        "method": "transported_jacobian",
        "target_only": True,
        "centered": not baseline,
        "operators": hashlib.sha256(raw).hexdigest(),
        "side": side,
        "step": step,
        "prior": ops["prior"],
        "terms": table,
        "checks": checks,
        "rates": rates,
        "original": sector["history_upper"],
        "incoming": incoming.tolist(),
        "history_upper": history_ratio(incoming, scale),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("work", type=Path)
    p.add_argument("side", choices=("plus", "minus"))
    p.add_argument("--step", type=int, default=881)
    p.add_argument("--baseline", action="store_true")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    out = integrate(args.work, args.step, args.side, baseline=args.baseline)
    print(args.side, args.step, out["history_upper"], flush=True)
    if args.check:
        require(
            not args.baseline
            and out
            == verified(c.load(records(args.step)[0]), args.step)[args.side]["feedback"]
        )
    else:
        label = "base" if args.baseline else "fb"
        path = args.work / f"{label}{args.step}{args.side}.json"
        with path.open("x", newline="\n") as fp:
            json.dump(out, fp, indent=2)
            fp.write("\n")
