"""Make an independent diagnostic case from the original Griffiths fixture."""

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

from audit_level import REFERENCE, case_bytes, prepare, sha, source_level
from audit_managed import VARIANTS, preflight, require


def create(folder, solver, variant):
    require(variant in VARIANTS.values(), "unknown variant")
    require(not folder.exists(), "new job directory required")
    digest = sha(solver)
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp) / "fixture"
        prepare(root, 1, REFERENCE)
        base = root / source_level(variant)
        case = Path(tmp) / "case.json"
        case.write_bytes(case_bytes((base / "case.json").read_bytes(), variant))
        subprocess.run(
            [
                solver,
                "prepare-durable-stages-job",
                base / "mesh.json",
                base / "ground.json",
                case,
                "8",
                folder,
            ],
            check=True,
        )
    receipt = preflight(folder)
    require(
        receipt["folder"] == variant
        and receipt["identity"]["solver_binary_sha256"] == digest == sha(solver),
        "changed executable or case",
    )
    return receipt


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("variant", choices=VARIANTS)
    cli.add_argument("folder", type=Path)
    cli.add_argument("solver", type=Path, help="trusted local solver executable")
    cli.add_argument("receipt", type=Path, help="new file for the input-only audit")
    args = cli.parse_args()
    require(not args.receipt.exists(), "new receipt required")
    receipt = create(
        args.folder.resolve(), args.solver.resolve(strict=True), VARIANTS[args.variant]
    )
    with args.receipt.open("x", encoding="utf8", newline="\n") as f:
        print(json.dumps(receipt, indent=2, allow_nan=False), file=f)
    print(receipt["folder"], receipt["elements"], receipt["five_percent_verdict"])
