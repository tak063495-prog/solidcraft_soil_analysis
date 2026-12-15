"""Build an offline explorer of NC-01 material differences at the two failed widths."""

import argparse
import json

from entry import HERE, require
from parent_archive import publish
from terminal_points import validated

TEMPLATE = HERE / "terminal-comparison.template.html"
PAGE = HERE / "terminal-comparison.html"


def render(data):
    raw = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    template = TEMPLATE.read_text(encoding="utf8")
    require(
        "<" not in raw and template.count("@@DATA@@") == 1, "invalid data or template"
    )
    return template.replace("@@DATA@@", raw).encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    body = render(validated())
    if args.check:
        require(PAGE.read_bytes() == body, "different NC-01 page")
    else:
        publish(PAGE, body)
    print(PAGE.name, len(body))
