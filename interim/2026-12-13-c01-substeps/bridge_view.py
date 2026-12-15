"""Append the two controlled recontact tests to a separate offline report."""

import argparse
from pathlib import Path

from loading_view import HERE, ORIGINAL, describe, read, render, require
from recontact_bridge_audit import FLOORS, OUT, validate
from sliding_view import expanded
from verify_loading_view import verify

PAGE = HERE / "recontact-bridge.html"


def catalog():
    data = expanded()
    latest = read(OUT)
    validate(latest)
    old = read(ORIGINAL)
    notes = dict(data["notes"])
    for mode, count in FLOORS.items():
        key = "bridge" + str(count)
        label = f"再接触の下限 {count}・{2 * count}・{4 * count}"
        notes[key] = (
            f"反転・復帰の分割下限を元に戻した条件から、再接触の下限だけを {count}、{2 * count}、{4 * count} に変更しました。"
            "全点滑り後の初期せん断と全点接触後の再接触で、荷重刻みの上限を維持しています。"
        )
        data["cases"][key] = describe(
            key, latest["cases"][mode]["trial"], old, label=label
        )
    return {**data, "notes": notes, "initial": "bridge14"}


def run(path, build, description):
    p = argparse.ArgumentParser(description=description)
    p.add_argument("--check", action="store_true")
    p.add_argument("--browser", type=Path)
    a = p.parse_args()
    data = build()
    page = render(data)
    if a.check:
        require(path.read_bytes() == page, "different comparison page")
    else:
        with path.open("xb") as f:
            f.write(page)
    for mode, r in data["cases"].items():
        print(
            mode,
            r.get("common"),
            r.get("passed"),
            r["smaller"],
            r["candidate"],
            r["total"],
        )
    if a.browser:
        verify(a.browser, path, data)


if __name__ == "__main__":
    run(PAGE, catalog, __doc__)
