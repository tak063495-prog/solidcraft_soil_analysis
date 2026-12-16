"""Cross-check the 868 continuation and build a self-contained review page."""

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "2026-12-17-advance"
sys.path.insert(0, str(PREVIOUS))
from publish_advance import Edition, check, check_plan, publish, read, records

# publish_advance adds the archived verification modules to the path.
# isort: split
from patch_dump import PINS, archive_depth
from publish_extension import sha
from slip_report import chain_to

FIRST = 868
END = 869
EDITION = Edition(
    HERE,
    PREVIOUS,
    FIRST,
    check_plan,
    (
        f"preflight-{END + 1}-plus",
        f"preflight-{END + 1}-minus",
        "fullcheck",
        "sector-868-plus",
        "sector-868-minus",
        "sensitivity",
        "targets",
    ),
)


def review(raw=None):
    rows, slope = check(raw, edition=EDITION, expected=END)
    transport = records(868)[0]
    previous = read(PREVIOUS / "slope.json")
    adj = read(HERE / "sensitivity.json")
    if (
        adj["sha256"] != previous["sha256"]
        or adj["site"] != 18716
        or not 0 < adj["keep"] <= len(previous["history"]) - 10
        or len(adj["rate"]) != len(previous["history"]) - 1
        or not np.isfinite(adj["rate"]).all()
        or adj["difference"] > 1.0e-5
        or max(
            abs(a - b)
            for a, b in zip(adj["rate"][adj["keep"] :], adj["forward"], strict=True)
        )
        != adj["difference"]
    ):
        raise ValueError("different initial sensitivities")
    targets = read(HERE / "targets.json")
    if (
        targets["sha256"] != slope["sha256"]
        or targets["full_candidate"]
        or {(r["keep"], r["hold"]) for r in targets["runs"]}
        != {(62, True), (60, False)}
        or any(
            r["trials"] != [{"target": 1.0, "solved": False}] for r in targets["runs"]
        )
    ):
        raise ValueError("mismatched terminal trials")
    history, head = chain_to(END)
    for side in ("plus", "minus"):
        record = read(HERE / f"sector-868-{side}.json")
        standard = read(transport)["sides"][side]
        if (
            record["step"] != 868
            or record["side"] != side
            or record["source"] != sha(transport)
            or record["prior"] != history[868]["prior"]
            or not 0 < record["tight"] < record["old"] == standard["history_upper"]
            or not all(
                0 <= new <= old
                for new, old in zip(
                    record["factors_ppb"], standard["factors_ppb"], strict=True
                )
            )
        ):
            raise ValueError("incompatible sector estimates")
        for step in range(FIRST, END + 1):
            proof = history[step]["sides"][side]
            a = proof["after"]
            if (
                a["depth"] != archive_depth(step)
                or a["last"] != a["depth"] + 5
                or any(
                    len(bytes.fromhex(PINS[step, side, depth])) != 32
                    for depth in (9, a["depth"])
                )
            ):
                raise ValueError("invalid integration depth")
    if head != read(HERE / "slip.json")["chain"]:
        raise ValueError("different chain")
    return rows, slope


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for key in ("out", "raw", "reference", "original", "fields"):
        p.add_argument(key, type=Path)
    opts = p.parse_args()
    review(opts.raw)
    publish(**vars(opts), edition=EDITION)
