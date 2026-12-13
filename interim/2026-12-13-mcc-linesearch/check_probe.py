"""Smoke-test the standard partition diagnostic before a full comparison."""

import argparse
import json
import subprocess
from pathlib import Path

from batch import inputs, require, validate
from study import payload


def check(exe):
    case = next(c for c, error in inputs() if error)

    def probe(args, data):
        return subprocess.run(
            [exe, *args], input=data, capture_output=True, timeout=30, check=False
        )

    invalid = dict(case, law=dict(case["law"], integration="backward_euler"))
    for args, data in [
        ([], payload([case])),
        (["--primal"], b""),
        (["--primal"], b"{}\n"),
        (["--retry-once"], payload([invalid])),
    ]:
        p = probe(args, data)
        require(
            p.returncode != 0 and not p.stdout and p.stderr,
            "invalid request not rejected cleanly",
        )
    cases = [dict(case, count=k, id=f"trial-{k}") for k in (0, 100001, 1)]
    p = probe(["--retry-once"], payload(cases))
    require(p.returncode == 0, "unexpected batch failure")
    rows = [json.loads(line) for line in p.stdout.splitlines()]
    for index, (item, row) in enumerate(zip(cases, rows, strict=True)):
        require(
            row["id"] == item["id"] and row["index"] == index, "misassociated probe row"
        )
        if index < 2:
            require(
                row["error"]
                and row["attempts"]
                == [{"count": item["count"], "error": row["error"]}],
                "retried invalid count",
            )
            validate(item, row)
        else:
            require(
                row["error"] is None
                and len(row["attempts"]) == 2
                and row["attempts"][0]
                == {
                    "count": 1,
                    "error": "material update failed: midpoint local line search failed",
                }
                and row["attempts"][1] == {"count": 2, "error": None},
                "wrong retry history",
            )
            validate(dict(item, count=2), row)
    print("Six invalid inputs rejected, one explicit retry succeeded.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    check(parser.parse_args().exe.resolve())
