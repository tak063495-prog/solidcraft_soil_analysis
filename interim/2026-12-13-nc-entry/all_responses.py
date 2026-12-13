"""Cross-check all 5,184 returned material records against separate point runs."""

import argparse
import gzip
import json
import sys
from pathlib import Path

from entry import HERE, INTERIM, require, sha
from first_batch import check_output, run
from parent_archive import publish

SOURCE = INTERIM / "2026-12-13-mcc-linesearch"
sys.path.insert(0, str(SOURCE))
from other_points import EXCLUDE, TRIALS, other_inputs, solve_level


def verify_all(inputs, build, root, other):
    first = HERE / "evidence/first-batch.json"
    run(inputs, build, root, first, True)
    calls, exponents, parents = other_inputs(inputs, root)
    old = json.loads((SOURCE / "other-points.json").read_bytes())
    results, receipt = solve_level(calls, other, 1, None)
    require(
        receipt == old["levels"]["1"] and parents == old["parents"], "changed reference"
    )
    width = 1296 - len(EXCLUDE)
    series = []
    for i, trial in enumerate(TRIALS):
        span = slice(i * width, (i + 1) * width)
        rows = [
            {"request": item, "physical_stress_exponent": exp}
            for item, exp in zip(calls[span], exponents[span], strict=True)
        ]
        require(
            [r["request"]["point"] for r in rows]
            == [p for p in range(1296) if p not in EXCLUDE],
            "overlap or missing points",
        )
        raw = gzip.decompress((root / f"trial-{trial}.stdout.gz").read_bytes())
        require(
            sha(raw) == json.loads(first.read_bytes())["controls"][i]["stdout"],
            "changed batch",
        )
        active = check_output(raw, rows, results[span])
        series.append(
            {
                "trial": trial,
                "control_points": len(EXCLUDE),
                "additional_points": len(rows),
                "active_plastic_points": active,
            }
        )
    return {
        "first_batch_sha256": sha(first.read_bytes()),
        "separate_point_receipt": receipt,
        "trials": series,
        "matched_points": len(calls) + len(TRIALS) * len(EXCLUDE),
        "tangent_components": len(TRIALS) * 1296 * 36,
        "recovered_stopped_parents": 0,
        "global_trials": 0,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("inputs", "build", "root", "other", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    report = verify_all(a.inputs, a.build, a.root, a.other)
    raw = (json.dumps(report, allow_nan=False, indent=2) + "\n").encode()
    if a.check:
        require(a.output.read_bytes() == raw, "different comparison")
    else:
        publish(a.output, raw)
    print(report["matched_points"], report["tangent_components"])
