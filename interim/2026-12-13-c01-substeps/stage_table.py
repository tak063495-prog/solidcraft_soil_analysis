"""Export two independently scored C-01 studies on a shared stage and field grid."""

import argparse
import csv
import io
from pathlib import Path

from assess import GRID, STAGES
from boundary_report import LABELS, STAGE_NAMES
from fixed_transfer import stage_verdict
from uniform import LEVELS, read, require

COLUMNS = (
    "meets",
    "trend",
    "coarse_norm",
    "fine_norm",
    "observed_order",
    "cosine",
    "coarse_mismatches",
    "fine_mismatches",
)


def rows(a, b):
    for report in (a, b):
        require(
            report["verdict"] == stage_verdict(report)
            and report["verdict"]["complete"]
            and report["common_coordinates"] == GRID * len(STAGES)
            and report["fields"].keys() == LABELS.keys(),
            "different stage coverage",
        )
    for n in LEVELS:
        require(
            a["levels"][str(n)]["input_sha256"] == b["levels"][str(n)]["input_sha256"],
            "different study inputs",
        )
    yield [
        "stage",
        "field",
        "stage_ja",
        "field_ja",
        "points",
        *(f"{case}_{k}" for case in ("base", "test") for k in COLUMNS),
        "fine_norm_change",
        "fine_ratio_test_over_base",
    ]
    for stage in (*STAGES, "common"):
        for name in LABELS:
            count = GRID * (len(STAGES) if stage == "common" else 1)
            row = [stage, name, STAGE_NAMES[stage], LABELS[name], count]
            norms = []
            for report in (a, b):
                data = report["fields"][name]
                metric = (
                    data["common"] if stage == "common" else data["by_stage"][stage]
                )
                if name in ("contact_status", "material_return"):
                    m, n = metric["mismatches"]
                    row.extend(
                        [int(metric["meets"]), None, None, None, None, None, m, n]
                    )
                else:
                    row.extend(
                        [
                            int(metric["meets"]),
                            *(metric[k] for k in COLUMNS[1:6]),
                            None,
                            None,
                        ]
                    )
                    norms.append(metric["fine_norm"])
            if norms:
                start, end = norms
                row.extend([end - start, end / start if start else None])
            else:
                row.extend([None, None])
            yield row


def render(base, test):
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerows(rows(base, test))
    return stream.getvalue().encode("utf-8-sig")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=Path)
    cli.add_argument("test", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    require(args.output.suffix.lower() == ".csv", "expected CSV output")
    raw = render(read(args.base), read(args.test))
    if args.check:
        require(raw == args.output.read_bytes(), "different CSV")
    else:
        with args.output.open("xb") as f:
            f.write(raw)
