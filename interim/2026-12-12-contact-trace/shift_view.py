"""Generate an offline decision timeline for all C-02 load stages."""

import argparse
import json

from shift_report import OUT, ROOT, compare, load

PAGE = ROOT / "reclosure.html"
TEMPLATE = ROOT.parent / "reclosure.template.html"


def render():
    report, series = compare()
    if report != load(OUT):
        raise ValueError("reclosure comparison changed")
    text = TEMPLATE.read_text(encoding="utf8")
    body = json.dumps(series, allow_nan=False, separators=(",", ":"))
    if "<" in body or text.count("@@STEPS@@") != 1:
        raise ValueError("wrong template data")
    return text.replace("@@STEPS@@", body).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    body = render()
    if args.check:
        if PAGE.read_bytes() != body:
            raise ValueError("different decision timeline")
    else:
        with PAGE.open("xb") as f:
            f.write(body)
