"""Compare a release build's complete computed results with retained experiments."""

import argparse
import hashlib
import json
from pathlib import Path

from restart import canonical, load, require, sha
from series import HERE

REFERENCE = {
    "series": HERE / "series.json",
    "water": HERE / "water.json",
    "mc": HERE.with_name("2026-12-12-mc-tangent") / "before.json",
}


def compare(group, folder, solver):
    expected = load(REFERENCE[group])
    file = "summary" if group == "mc" else group
    report = load(folder / (file + ".json"))
    require(report["solver_sha256"] == solver, "wrong solver")
    require(report["cases"].keys() == expected["cases"].keys(), "missing case")
    if group == "water":
        require(report["affine"] == expected["affine"], "changed analytic samples")
    output = {}
    for name, row in report["cases"].items():
        raw = (
            folder / (name + ".json")
            if group == "mc"
            else folder / name / "stage-results.json"
        )
        source = sha(raw)
        require(
            source == row["raw_sha256" if group == "mc" else "sha256"],
            "raw file changed",
        )
        data = load(raw)
        require(
            data["complete"]
            and data["provenance"].pop("solver_binary_sha256") == solver,
            "incomplete or wrong producer",
        )
        digest = hashlib.sha256(canonical(data)).hexdigest()
        require(
            digest == row["stable_sha256"] == expected["cases"][name]["stable_sha256"],
            f"{group} {name} differs",
        )
        output[name] = {"result_sha256": source, "stable_sha256": digest}
    return output


def verify(receipt):
    require(set(receipt["groups"]) == set(REFERENCE), "missing group")
    for group, study in REFERENCE.items():
        expected = load(study)
        current = receipt["groups"][group]
        require(set(current) == set(expected["cases"]), "wrong cases")
        for name, files in current.items():
            sample = expected["cases"][name]
            require(
                files["stable_sha256"] == sample["stable_sha256"], "history differs"
            )
            require(len(files["result_sha256"]) == 64, "missing raw hash")
    print({k: len(v) for k, v in receipt["groups"].items()}, receipt["solver_sha256"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--capture", type=Path, nargs=4, metavar=("SOLVER", "SERIES", "WATER", "MC")
    )
    parser.add_argument("--receipt", type=Path, default=HERE / "production.json")
    args = parser.parse_args()
    if args.capture:
        exe, *folders = args.capture
        digest = sha(exe)
        result = {
            "solver_sha256": digest,
            "groups": {
                k: compare(k, d, digest)
                for k, d in zip(REFERENCE, folders, strict=True)
            },
        }
        require(sha(exe) == digest, "solver changed")
        verify(result)
        with args.receipt.open("x", newline="\n") as f:
            print(json.dumps(result, indent=2), file=f)
    else:
        verify(load(args.receipt))
