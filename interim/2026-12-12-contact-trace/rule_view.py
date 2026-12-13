"""Bundle the finite C-02 matrix into a standalone comparison page."""

import argparse
import json
from pathlib import Path

from rule_matrix import HERE, PATH, load, report

PAGE = HERE / "rule-matrix.html"


def render():
    matrix = report()
    if matrix != load(PATH):
        raise ValueError("changed comparison")
    body = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    data = json.dumps(matrix, separators=(",", ":"), allow_nan=False)
    if "<" in data or body.count("__MATRIX__") != 1:
        raise ValueError("unsafe template")
    return body.replace("__MATRIX__", data).encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    content = render()
    if parser.parse_args().check:
        if content != PAGE.read_bytes():
            raise ValueError("different page")
    else:
        with PAGE.open("xb") as f:
            f.write(content)
