"""Build a self-contained three-rule comparison from the audited C-02 histories."""

import argparse
import json

from duffy_history_report import (
    FIRST,
    KEYS,
    METRICS,
    OUT,
    compare_history,
    load,
    require,
)

PAGE = OUT.with_suffix(".html")
TEMPLATE = PAGE.parent.parent / "history-rules.template.html"


def render(report, series):
    require(report == load(OUT), "changed comparison")
    require(
        all(
            hi > 0
            for rules in series.values()
            for rows in rules.values()
            for _, *pairs in rows
            for _, hi in pairs
        ),
        "log scale requires positive upper bounds",
    )
    data = {
        "first": FIRST,
        "limit": report["threshold_ppb"],
        "stages": report["stage_counts"],
        "rules": KEYS,
        "metrics": METRICS,
        "summary": report["sides"],
        "series": {
            side: {
                key: [row[1] + row[2] for row in rows] for key, rows in rules.items()
            }
            for side, rules in series.items()
        },
    }
    raw = json.dumps(data, allow_nan=False, separators=(",", ":"))
    template = TEMPLATE.read_text(encoding="utf8")
    require("<" not in raw and template.count("@@DATA@@") == 1, "unsafe page data")
    return template.replace("@@DATA@@", raw).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    page = render(*compare_history())
    if args.check:
        require(page == PAGE.read_bytes(), "changed history page")
    else:
        with PAGE.open("xb") as file:
            file.write(page)
    print(PAGE.name, len(page))
