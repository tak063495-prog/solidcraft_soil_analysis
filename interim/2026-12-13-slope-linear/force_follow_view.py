"""Build a standalone comparison of native slope predictors and their corrections."""

import argparse
import csv
import io
import json

from compare import load, require
from experiment import HERE
from force_chain_report import MATCH, ORDER
from force_follow_path import REPLAY
from force_gravity import PARENT
from force_nested import SPAN
from recheck_audit import write

ROOT = HERE / "native-follow"
PAGE = ROOT / "index.html"


def bundle():
    direct = load(MATCH / "summary.json")
    chain = load(REPLAY / "summary.json")
    follow = load(ROOT / "summary.json")
    require(
        all(
            r["full_gravity"] is False and r["committed"] == PARENT
            for r in (direct, chain, follow)
        )
        and chain["minimum_increment"] == SPAN,
        "changed scope",
    )
    history = {a["divisor"]: a for a in follow["trials"]}
    reused = {a["divisor"]: a for a in chain["sequential"]}
    rows = []
    base = PARENT
    for d, item in zip(ORDER, chain["independent"], strict=True):
        expected = direct["points"][str(d)]
        g = PARENT + SPAN / d
        require(
            expected["gravity"] == item["gravity"] == g
            and item["divisor"] == d
            and expected["native"] == item["corrected"]
            and expected["trial_zero"] == (item["corrected"] <= 1e-8)
            and item["local_checks"] == (True if expected["trial_zero"] else None),
            "different native check",
        )
        row = {
            "divisor": d,
            "gravity": g,
            "independent": expected["native"],
            "secant": item["secant"],
            "held": item["held"],
            "frozen": expected["frozen"],
            "from_gravity": None,
            "before": None,
            "after": None,
            "updates": None,
            "change_m": None,
            "strain": None,
        }
        if d in history:
            trial = history[d]
            require(
                base is not None
                and trial["base"] == base
                and trial["gravity"] == g
                and trial["passed"] == (trial["corrected"] <= 1e-8)
                and (
                    trial["strain"] is None
                    if not trial["passed"]
                    else trial["strain"] <= item["limit"]
                )
                and (d not in reused or reused[d]["corrected"] == trial["initial"]),
                "incorrect sequence",
            )
            row.update(
                from_gravity=base,
                before=trial["initial"],
                after=trial["corrected"],
                updates=trial["updates"],
                change_m=trial["change_m"],
                strain=trial["strain"],
            )
            base = g if trial["passed"] else None
        else:
            require(base is None, "skipped point")
        rows.append(row)
    require(
        list(history) == list(ORDER[:4])
        and list(reused) == list(ORDER[:3])
        and base is None,
        "changed stop",
    )
    data = io.StringIO()
    out = csv.DictWriter(data, fieldnames=list(rows[0]), lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
    return {"rows": rows, "csv": data.getvalue()}


def render():
    source = (HERE / "force_follow_view.html").read_text(encoding="utf8")
    values = json.dumps(bundle(), allow_nan=False, separators=(",", ":"))
    require("<" not in values and source.count("__DATA__") == 1, "invalid template")
    return source.replace("__DATA__", values).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    write(PAGE, render(), cli.parse_args().check)
