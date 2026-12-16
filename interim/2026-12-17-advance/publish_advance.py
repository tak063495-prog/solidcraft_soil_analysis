"""Package the advance after checking the same branch, history and failure records."""

import argparse
import sys
from pathlib import Path

import numpy as np
from recalculate import HERE, PREV, controls_for

sys.path.insert(0, str(PREV))
from publish_extension import Edition, publish, read, summary

sys.path.insert(0, str(PREV.parent / "2026-12-16-accuracy"))
from feedback_857 import records, verified
from slip_report import chain_to, gather


def check_plan(previous, slope, plan):
    prefix, controls = controls_for(np.asarray(previous["history"])[:, 0], plan)
    return (
        np.array_equal(controls, np.asarray(slope["history"])[:-1, 0])
        and slope["shared_increments"] == prefix
        and slope["history"][:prefix] == previous["history"][:prefix]
    )


ADVANCE = Edition(
    HERE,
    PREV,
    865,
    check_plan,
    ("preflight-868-plus", "preflight-868-minus", "fullcheck"),
)


def check(raw=None, *, edition=ADVANCE, expected=867):
    rows, s = summary(edition)
    slip = read(edition.folder / "slip.json")
    last = slip["last"]
    chain, head = chain_to(last)
    trials = read(edition.folder / "fullcheck.json")
    if (
        trials["sha256"] != s["sha256"]
        or trials["target"] != 1.0
        or trials["factor"] != 1.35
        or trials["full_candidate"]
        or {k for k, f, ok in trials["trials"] if f == 1.35 and not ok}
        != set(range(62, 68))
        or any(ok and f == 1.35 for k, f, ok in trials["trials"])
    ):
        raise ValueError("different full load trials")
    if (
        last != expected
        or head != slip["chain"]
        or len(rows) != 2 * (last + 1 - edition.first)
    ):
        raise ValueError("incomplete continuation")
    if (
        raw is not None
        and gather(raw / f"cert{last}", last, report_failures=True) != slip
    ):
        raise ValueError("mismatched slip data")
    for step in range(edition.first, last + 2):
        transport, _, prior, _, _ = records(step)
        payload = read(transport)
        if prior != chain_to(step - 1)[1] or payload["prior"] != prior:
            raise ValueError("mismatched history")
        data = verified(payload, step)
        for side in ("plus", "minus"):
            if step == last + 1:
                diag = read(edition.folder / f"preflight-{step}-{side}.json")
                if (
                    diag["record"] != data[side]["record"]
                    or diag["step"] != step
                    or diag["side"] != side
                    or not 0
                    <= diag["signed_lower_ppb"]
                    <= diag["signed_upper_ppb"]
                    < 10**9
                ):
                    raise ValueError("different preflight")
            if step <= last and data[side] != chain[step]["sides"][side]["transport"]:
                raise ValueError("mismatched force history")
    return rows, s


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for key in ("out", "raw", "reference", "original", "fields"):
        p.add_argument(key, type=Path)
    opt = p.parse_args()
    check(opt.raw)
    publish(**vars(opt), edition=ADVANCE)
