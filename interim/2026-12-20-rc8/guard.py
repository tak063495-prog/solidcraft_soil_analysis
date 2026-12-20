"""Check that an absolute slip transfer independently fits every archived force box."""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-12-contact-trace"))
from feedback_857 import records, verified
from transport_response import compute


def run(base, side, step, dest):
    pre = records(step)[0]
    old = verified(json.loads(pre.read_bytes()), step)[side]["feedback"]
    fresh = compute(base, side, step)
    ratio = max(a / b for a, b in zip(fresh["incoming"], old["incoming"], strict=True))
    print(
        "comparison",
        step,
        side,
        ratio,
        old["history_upper"],
        fresh["history_upper"],
        flush=True,
    )
    path = dest / f"abs{step}{side}.json"
    with path.open("x", newline="\n") as fp:
        json.dump(fresh, fp, indent=2, allow_nan=False)
        fp.write("\n")
    if any(a > b for a, b in zip(fresh["incoming"], old["incoming"], strict=True)):
        raise ValueError("not included")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("base", type=Path)
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("step", type=int, choices=range(864, 878))
    cli.add_argument("dest", type=Path)
    run(**vars(cli.parse_args()))
