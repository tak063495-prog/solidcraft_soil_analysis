"""Export the two verified paths and an explicitly diagnostic third path at 661 nodes."""

import argparse
import csv
import gzip
import io
import json
from pathlib import Path

import numpy as np
from audit_level import REFERENCE, SECANT, comparison
from matched_audit import EVIDENCE, diagnostics, events, measure
from retain import verify
from secant_path import BASE, HERE, read, require


def checked(folder):
    data = read(folder / "summary.json")
    current = measure(read(folder / "build.json"), events(folder / "trial.jsonl"))
    require(
        data["end"]["complete"]
        and data["same_accepted_coordinates"]
        and all(data[k] == v for k, v in current.items()),
        "unverified capped run",
    )
    sample = json.loads(gzip.decompress((folder / "matched-xz.json.gz").read_bytes()))
    require(
        diagnostics(sample) == data["diagnostic"]
        and data["five_percent_verdict"] == "indeterminate",
        "different diagnostic fields",
    )
    return sample


def export(folder=EVIDENCE):
    target = comparison.load_reference(REFERENCE)
    a, b, c = verify(BASE), verify(HERE / SECANT), checked(folder)
    require(
        [node[0] for node in target["nodes"]] == list(range(1, 662)),
        "different node order",
    )
    output = io.StringIO(newline="")
    table = csv.writer(output, lineterminator="\n")
    table.writerow(
        [
            "node",
            "x_m",
            "z_m",
            "depth_m",
            *[
                prefix + "_" + axis + "_m"
                for prefix in (
                    "reference",
                    "a",
                    "b",
                    "c_diagnostic",
                    "b_minus_a",
                    "c_minus_a",
                    "b_minus_c",
                )
                for axis in ("ux", "uz")
            ],
        ]
    )
    peaks = {}
    for y in comparison.DEPTHS:
        x1, x2, x3 = (np.asarray(s[y], float) for s in [a, b, c])
        changes = {"b_minus_a": x2 - x1, "c_minus_a": x3 - x1, "b_minus_c": x2 - x3}
        for label, values in changes.items():
            norms = np.linalg.norm(values, axis=1)
            i = int(np.argmax(norms))
            if label not in peaks or norms[i] > peaks[label]["norm_m"]:
                peaks[label] = {
                    "node": i + 1,
                    "depth_m": float(y),
                    "norm_m": float(norms[i]),
                }
        for i, node in enumerate(target["nodes"]):
            table.writerow(
                [
                    *node[:3],
                    y,
                    *target["displacement_xz_m"][i],
                    *x1[i],
                    *x2[i],
                    *x3[i],
                    *(v for p in changes.values() for v in p[i]),
                ]
            )
    return output.getvalue().encode(), peaks


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--folder", type=Path, default=EVIDENCE)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    raw, peaks = export(args.folder)
    if not args.check:
        with args.output.open("xb") as f:
            f.write(raw)
    require(args.output.read_bytes() == raw, "changed node table")
    print(json.dumps(peaks, indent=2))
