"""Embed validated C-02 slip histories into a standalone Japanese viewer."""

import argparse
import json
from pathlib import Path

from slip_report import COLUMNS, ROOT, archive, load

PAGE = ROOT / "history.html"


def payload():
    data = {}
    for depth, (info, series) in archive([6, 7, 8]).items():
        if info != load(ROOT / f"bounded-{depth}.json"):
            raise ValueError("different history aggregates")
        for side, rows in series.items():
            group = info["sides"][side]
            data[side + depth] = {
                "csv": COLUMNS + "\n" + "\n".join(rows) + "\n",
                "groups": {
                    name: [
                        d["steps"],
                        d["relative_upper_ppb"],
                        d["signed_relative_upper_ppb"],
                        d["steps_bounded"],
                    ]
                    for name, d in group.items()
                },
            }
    return data


def render():
    encoded = json.dumps(payload(), separators=(",", ":"))
    if "<" in encoded:
        raise ValueError("unexpected markup")
    source = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    if source.count("__HISTORIES__") != 1:
        raise ValueError("bad template")
    return source.replace("__HISTORIES__", encoded).encode("utf-8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    data = render()
    if cli.parse_args().check:
        if PAGE.read_bytes() != data:
            raise ValueError("different HTML")
    else:
        with PAGE.open("xb") as f:
            f.write(data)
