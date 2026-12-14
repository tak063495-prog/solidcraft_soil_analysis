"""Verify signed cumulative work products through all stages after full opening."""

import argparse
from pathlib import Path

import numpy as np
from dissipation_carry import decompose
from dissipation_origin import NAME, grid
from matched_audit import HERE, LEVELS, read, require, save, sha

ORIGINAL = HERE / "opening-75.json"
TRIAL = HERE / "recontact-75.json"
OUT = HERE / "recontact-carry.json"


def signed_terms(row):
    """Group exact products by whether they precede or follow the end of recontact."""
    matrix = [[int(v) for v in line] for line in row["matrix_numerators"]]
    require(
        len(matrix) == 3 and all(len(line) == 3 for line in matrix),
        "wrong factor shape",
    )
    carried = sum(sum(line[:2]) for line in matrix[:2])
    added = matrix[2][2]
    cross = sum(line[2] for line in matrix[:2]) + sum(matrix[2][:2])
    require(
        carried + cross + added == int(row["dot_numerator"]), "different dot product"
    )
    return {"carried": str(carried), "mixed": str(cross), "added": str(added)}


def load_values(folder, report):
    values = []
    for n in LEVELS:
        row = report["levels"][str(n)]
        record = row["receipt"]
        prefix = folder / str(n)
        require(
            row["complete"]
            and row["within_cap"]
            and read(prefix / "receipt.json") == record,
            "wrong solve receipt",
        )
        data = grid(
            prefix / "dissipation.jsonl",
            {
                "dissipation_sha256": record["dissipation.jsonl"],
                "accepted": row["accepted"],
            },
        )
        path = prefix / "fields" / (NAME + ".bin")
        meta = row["fields"]["fields"][NAME]
        require(
            meta["dtype"] == "<f8"
            and meta["shape"] == [32]
            and sha(path) == meta["sha256"],
            "wrong field data",
        )
        require(
            np.array_equal(np.fromfile(path, dtype="<f8"), data.ravel()),
            "different common samples",
        )
        values.append(data)
    return np.stack(values)


def decompose_history(values, report):
    result = decompose(values, report["fields"][NAME])
    for stage, row in result["stages"].items():
        if stage != "recontact":
            row["terms"] = signed_terms(row)
    return result


def trace(folder, report):
    return decompose_history(load_values(folder, report), report)


def compare(base, trial, *, mid=False):
    source = HERE / "recontact-75-mid.json" if mid else TRIAL
    label = "recontact_75_mid" if mid else "recontact_75"
    report = read(source)
    require(report["reference"] == sha(ORIGINAL), "different original")
    left, right = trace(base, read(ORIGINAL)), trace(trial, report[label])

    def opening(record):
        denom = 1 << record["denominator_power_of_two"]
        later = [item for k, item in record["stages"].items() if k != "recontact"]
        require(
            len({item["terms"]["carried"] for item in later}) == 1,
            "different inherited products",
        )
        values = {
            int(item["matrix_numerators"][0][0]) for item in record["stages"].values()
        }
        require(len(values) == 1, "different opening products")
        return values.pop(), denom

    la, ld = opening(left)
    ra, rd = opening(right)
    require(la * rd == ra * ld, "different opening contribution before refinement")
    return {
        "baseline_sha256": sha(ORIGINAL),
        "trial_sha256": sha(source),
        "baseline": left,
        "trial": right,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=Path)
    cli.add_argument("trial", type=Path)
    cli.add_argument("--output", type=Path, default=OUT)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = compare(args.base, args.trial)
    if args.check:
        require(data == read(args.output), "different signed products")
    else:
        save(args.output, data)
