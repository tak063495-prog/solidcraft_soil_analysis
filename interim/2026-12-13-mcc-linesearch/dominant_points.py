"""Audit stopping iterations for the stress and tangent peaks of P20 assembly."""

import argparse
import hashlib
import json
import math
import subprocess
from collections import Counter
from pathlib import Path

import numpy as np
from assembly_inputs import REMAINING, verified
from batch import HERE, ORDER, STRESS, check, require, run, save, sha
from other_points import BINARY, TRIALS, other_inputs
from replay import verify_batch
from study import payload

TRACE = "a40594834714451683fbb3bddad33aabfd9d29875226ba81c2424a9133760078"
FACTORS = (1, 16, 64, 128, 160, 192, 224, 256, 512)
POINTS = (297, 251)


def prepare(inputs, archives):
    calls, exponents, parents = other_inputs(inputs, archives)
    ledger = verified(HERE / "other-points.json", REMAINING)
    require(parents == ledger["parents"], "different parents")
    selected = {}
    for i, item in enumerate(calls):
        if item["point"] in POINTS:
            require(item["count"] == 1, "unexpected base partition")
            selected[item["id"]] = (i, item, exponents[i])
    cases = []
    positions = []
    for trial in TRIALS:
        for point in POINTS:
            key = f"{trial}/{point}"
            pos, item, exp = selected[key]
            positions.append((key, pos, exp))
            for f in FACTORS:
                cases.append(dict(item, id=f"{key}/{f}", count=f))
    return cases, positions, ledger


def produce(folder, cases, control, trace, *, expected=(BINARY, TRACE)):
    require((sha(control), sha(trace)) == expected, "different probe")
    folder.mkdir()
    source, dest = folder / "inputs.jsonl", folder / "trace.jsonl"
    source.write_bytes(payload(cases))
    raw, digest = run(control, cases)
    require(digest == sha(source), "mismatched baseline inputs")
    (folder / "control.jsonl").write_bytes(raw)
    subprocess.run([trace.resolve(), source, dest], check=True)
    require((sha(control), sha(trace)) == expected, "changed probe")


def check_archived(positions, folder, ledger, rows):
    count = 0
    for i, factor in enumerate(FACTORS):
        if str(factor) not in ledger["levels"]:
            continue
        raw = (folder / f"other-{factor}.jsonl").read_bytes()
        require(
            hashlib.sha256(raw).hexdigest() == ledger["levels"][str(factor)]["outputs"],
            "different archived material results",
        )
        lines = raw.splitlines()
        for j, (_, pos, _) in enumerate(positions):
            old = json.loads(lines[pos])
            require(old["index"] == pos, "archived ordering")
            current = rows[j * len(FACTORS) + i]
            require(dict(current, index=pos) == old, "changed archived response")
            count += 1
    return count


def observations(events, controls, samples):
    """Observe without bypassing the full independent replay of all events."""
    index = -1
    for row in events:
        topic = row["event"]
        if topic == "begin":
            index += 1
            histogram = Counter()
            norms = []
            first = []
        elif topic == "system":
            if row["iteration"] == 1:
                first.append(row["residual_norm"])
            if row["converged"]:
                histogram[row["iteration"]] += 1
                norms.append(row["residual_norm"])
        elif topic == "end":
            require(row == controls[index], "different terminal response")
            require(
                row["error"] is None
                and len(norms) == row["update"]["plastic_substeps"],
                "incomplete plastic history",
            )
            samples.append(
                {
                    "corrections": {str(k): v for k, v in sorted(histogram.items())},
                    "norm_after_first": [min(first), max(first)] if first else None,
                    "max_terminal_norm": max(norms, default=None),
                }
            )
        yield row


def differences(groups, rows, samples):
    result = {}
    for j, (key, _, exp) in enumerate(groups):
        start = j * len(FACTORS)
        table = {}
        for i, f in enumerate(FACTORS):
            row = rows[start + i]
            stress = np.array(row["update"]["state"][STRESS])
            tangent = np.array(row[ORDER])
            data = table[str(f)] = dict(samples[start + i])
            data["plastic_substeps"] = row["update"]["plastic_substeps"]
            for ref in (128, 256, 512):
                control = rows[start + FACTORS.index(ref)]
                dstress = stress - control["update"]["state"][STRESS]
                base = np.array(control[ORDER])
                data[f"vs_{ref}"] = {
                    "stress_kpa": math.ldexp(float(np.linalg.norm(dstress)), exp),
                    "relative_tangent": float(
                        np.linalg.norm(tangent - base) / np.linalg.norm(base)
                    ),
                }
        result[key] = {"exponent": exp, "levels": table}
    return result


def verify_probes(folder, cases, positions, tolerance):
    source = folder / "inputs.jsonl"
    trace = folder / "trace.jsonl"
    control = folder / "control.jsonl"
    require(source.read_bytes() == payload(cases), "different trace input")
    rows = check(cases, control.read_bytes())
    samples = []
    with trace.open("rb") as stream:
        audit = verify_batch(
            observations(map(json.loads, stream), rows, samples),
            [(r, None) for r in cases],
            len(cases),
            sha(source),
            tolerance=tolerance,
        )
    require(
        not audit["outcome_mismatches"] and len(samples) == len(cases), "trace mismatch"
    )
    return rows, {
        "control": sha(control),
        "inputs": sha(source),
        "trace": sha(trace),
        "calls": len(cases),
        "directions": audit["directions"],
        "groups": audit["groups"],
        "points": differences(positions, rows, samples),
    }


def audit(inputs, archives, other, folder, probes):
    cases, positions, ledger = prepare(inputs, archives)
    if probes:
        produce(folder, cases, *probes)
    rows, report = verify_probes(folder, cases, positions, 1e-12)
    return {
        "control_binary": BINARY,
        "trace_binary": TRACE,
        "archived_matches": check_archived(positions, other, ledger, rows),
        **report,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("inputs", "archives", "other", "folder", "output"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--run", type=Path, nargs=2, metavar=("CONTROL", "TRACE"))
    args = parser.parse_args()
    info = audit(args.inputs, args.archives, args.other, args.folder, args.run)
    if args.run:
        save(args.output, info)
    else:
        require(
            info == json.loads(args.output.read_bytes()), "different iteration report"
        )
    print(info["calls"], info["archived_matches"], info["directions"])


if __name__ == "__main__":
    main()
