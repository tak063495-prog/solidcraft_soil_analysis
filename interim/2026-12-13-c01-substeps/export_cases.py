"""Export standalone C-01 input JSONs and measured trial counts using only Python's standard library."""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEVELS = (256, 512, 1024)
PATHS = {
    "opening-80": ("mid-reclosure.json", (0.8, -0.1, 0.1)),
    "opening-90": ("opening-90.json", (0.9, -0.1, 0.1)),
    "original": ("fixed-transfer-original.json", (1.0, -0.1, 0.1)),
    "alternate": ("fixed-transfer-alternate.json", (1.0, -0.075, 0.06)),
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def build(route, n, record):
    _, factors = PATHS[route]
    template = HERE / f"ninety-cases/n{n}.json"
    data = json.loads(template.read_bytes())
    for index, stage, factor in zip(
        (1, 3, 4), ("open", "reverse", "reload"), factors, strict=True
    ):
        target = data["stages"][index]
        require(target["name"] == stage, "different stage order")
        target["target_factor"] = factor
    raw = (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()
    require(digest(raw) == record["input_sha256"], f"changed input for {route}, N={n}")
    if route == "opening-80":
        require(
            raw == (HERE / f"midpoint-cases/n{n}.json").read_bytes(),
            "different midpoint",
        )
    if route == "opening-90":
        require(raw == template.read_bytes(), "different template")
    return raw


def bundle():
    result = {}
    summary = io.StringIO(newline="")
    table = csv.writer(summary, lineterminator="\n")
    table.writerow(
        [
            "file",
            "level",
            "open",
            "reverse",
            "reload",
            "attempts",
            "accepted",
            "rejected",
            "complete",
            "input_sha256",
            "report_sha256",
        ]
    )
    for route, (name, factors) in PATHS.items():
        source = (HERE / name).read_bytes()
        report = json.loads(source)
        require(report.get("route", route) == route, "wrong report")
        for n in LEVELS:
            record = report["levels"][str(n)]
            path = f"{route}-n{n}.json"
            result[path] = build(route, n, record)
            total, accepted = record["attempts"], record["accepted"]
            require(
                0 <= accepted <= total
                and sum(t["attempts"] for t in record["stages"]) == total
                and sum(t["accepted"] for t in record["stages"]) == accepted,
                "inconsistent recorded attempts",
            )
            table.writerow(
                [
                    path,
                    n,
                    *factors,
                    total,
                    accepted,
                    total - accepted,
                    record["complete"],
                    digest(result[path]),
                    digest(source),
                ]
            )
    result["cases.csv"] = summary.getvalue().encode()
    return result


def export(folder, check):
    files = bundle()
    if not check:
        folder.mkdir(parents=True)
    for name, raw in files.items():
        path = folder / name
        if not check:
            with path.open("xb") as stream:
                stream.write(raw)
        require(path.read_bytes() == raw, f"changed file: {name}")
    return len(files) - 1


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    print(export(args.output, args.check), "verified input files")
