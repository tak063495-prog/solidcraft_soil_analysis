"""Compare original and tighter local stopping tests on identical archived probes."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from assembly_inputs import verified
from batch import HERE, ORDER, STRESS, check, require, save, sha
from build import EXE
from dominant_points import FACTORS, prepare, produce, verify_probes

MIDPOINT = "3c08316b57d9d4d9cbab2461fc1458792ae54332fc58b214b716c6c088698271"
ORIGINAL = "7a6ed584a3e54a1e507aba9a92dc4b9c390be81cd30fa50a18835de88d8b2a1f"


def compare(inputs, archives, standard, work, folder, run):
    original = verified(HERE / "dominant.json", ORIGINAL)
    cases, positions, _ = prepare(inputs, archives)
    old = standard / "control.jsonl"
    require(sha(old) == original["control"], "different original")
    before = check(cases, old.read_bytes())
    source = work / "crate/src/mcc_midpoint.rs"
    require(sha(source) == MIDPOINT, "different midpoint implementation")
    binaries = work / "crate/target/release/examples"
    probes = [binaries / (name + EXE) for name in ("baseline", "mcc_midpoint_trace")]
    digests = tuple(map(sha, probes))
    if run:
        produce(folder, cases, *probes, expected=digests)
    rows, report = verify_probes(folder, cases, positions, 1e-14)
    require(report["inputs"] == original["inputs"], "different material arguments")
    for j, (key, _, exp) in enumerate(positions):
        for i, factor in enumerate(FACTORS):
            idx = j * len(FACTORS) + i
            left, right = before[idx], rows[idx]
            delta = (
                np.array(left["update"]["state"][STRESS])
                - right["update"]["state"][STRESS]
            )
            base = np.array(right[ORDER])
            report["points"][key]["levels"][str(factor)]["vs_original"] = {
                "identical": left == right,
                "stress_kpa": math.ldexp(float(np.linalg.norm(delta)), exp),
                "relative_tangent": float(
                    np.linalg.norm(base - left[ORDER]) / np.linalg.norm(base)
                ),
            }
    return {
        "standard_report": ORIGINAL,
        "tight_source": MIDPOINT,
        "control_binary": digests[0],
        "trace_binary": digests[1],
        "stopping_norm": 1e-14,
        **report,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("inputs", "archives", "standard", "work", "folder", "output"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--run", action="store_true")
    args = parser.parse_args()
    info = compare(
        args.inputs, args.archives, args.standard, args.work, args.folder, args.run
    )
    if args.run:
        save(args.output, info)
    else:
        require(
            info == json.loads(args.output.read_bytes()), "different tolerance report"
        )
    print(info["calls"], info["directions"])


if __name__ == "__main__":
    main()
