"""Generate a separate eight-path comparison, retaining the original offline page."""

import argparse
from pathlib import Path

from loading_view import HERE, ORIGINAL, catalog, describe, read, render, require
from loading_view import OUT as OLD
from sliding_cap_audit import MODES, OUT, validate
from verify_loading_view import verify

PAGE = HERE / "sliding-cap.html"
LABELS = {
    "uniform": "統一後に全点滑りで刻みを制限",
    "restored": "反転・復帰の下限を元に戻す",
}
NOTES = {
    "uniform": "分割下限の統一に加え、初期せん断で受理した経路の始点・中間点・終点がすべて全点滑りなら、次の荷重刻みを基本幅の半分以下に制限しました。再接触で全点が接触した後の制限も維持しています。",
    "restored": "全点滑り後の制限を初期せん断だけに使い、反転・復帰だけ分割下限を元の 8、16、32 に戻しました。再接触までは、分割下限を統一して全点滑り後の制限を加えた条件と同じ計算です。",
}


def expanded():
    report = read(OUT)
    validate(report)
    data = catalog(read(OLD))
    base = read(ORIGINAL)
    for mode in MODES:
        data["cases"][mode] = describe(
            mode, report["cases"][mode]["trial"], base, label=LABELS[mode]
        )
    return {**data, "notes": NOTES, "initial": "uniform"}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    p.add_argument("--browser", type=Path)
    a = p.parse_args()
    data = expanded()
    page = render(data)
    if a.check:
        require(PAGE.read_bytes() == page, "different eight-path comparison")
    else:
        with PAGE.open("xb") as target:
            target.write(page)
    for mode, case in data["cases"].items():
        print(
            mode,
            case.get("common"),
            case.get("passed"),
            case["smaller"],
            case["candidate"],
            case["total"],
        )
    if a.browser:
        verify(a.browser, PAGE, data)
