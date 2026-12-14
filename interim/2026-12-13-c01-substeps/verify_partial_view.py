"""Check the local C-01 stage table, origin cursor and every downloaded row."""

import argparse
import csv
from pathlib import Path

from partial_view import GRID, LEVELS, PAGE, PAIRS, payload, render
from playwright.sync_api import sync_playwright


def verify(page, path, data):
    errors = []
    page.on("pageerror", lambda err: errors.append(str(err)))
    page.goto(path.resolve().as_uri())
    assert page.locator("#mode option").count() == len(data)
    for i, report in enumerate(data):
        page.locator("#mode").select_option(str(i))
        for score, text in zip(
            report["scores"],
            page.locator("#scores > div").all_inner_texts(),
            strict=True,
        ):
            assert f"{score['passed']} / 154" in text
            assert ("合格" if score["success"] else "未達") in text
        for k, pair in enumerate(PAIRS):
            page.locator("#pair").select_option(pair)
            part = report["pairs"][pair]
            close = part["recontact"]
            assert page.locator("#changes tr").count() == 6
            assert page.locator("#carry tr").count() == 6
            slider = page.locator("#sample")
            for phase in ("0", "1"):
                page.locator("#phase").select_option(phase)
                assert page.locator("svg rect").count() == GRID
                for key, target in [("Home", 1), ("End", GRID)]:
                    slider.press(key)
                    assert int(slider.input_value()) == target
                    assert f"標本 {target} /" in page.locator("#cursor").inner_text()
                    assert page.evaluate(
                        "document.documentElement.scrollWidth <= innerWidth"
                    )
                page.locator("#trace").click()
                assert abs(int(slider.input_value()) - GRID / 2) <= 2
            page.locator("#peak").click()
            position = int(page.locator("#phase").input_value()) * GRID + int(
                slider.input_value()
            )
            assert position == close["largest_origin"]
            for n in LEVELS[k : k + 2]:
                a, b, _ = report["accepted"][str(n)][position - 1]
                assert f"{a} → {b} 件" in page.locator("#detail").inner_text()
            with page.expect_download() as pending:
                page.locator("#csv").click()
            file = pending.value
            assert file.suggested_filename == f"c01-{report['comparison']}-{pair}.csv"
            with file.path().open(encoding="utf8", newline="") as stream:
                header, *rows = csv.reader(stream)
            assert header[2:9] == report["interval_columns"]
            assert len(rows) == 2 * GRID
            for j, (line, expected) in enumerate(
                zip(rows, close["intervals"], strict=True)
            ):
                assert line[:2] == [report["stages"][j // GRID], str(j % GRID + 1)]
                assert list(map(float, line[2:9])) == expected
                counts = [
                    int(x)
                    for n in LEVELS[k : k + 2]
                    for x in report["accepted"][str(n)][j]
                ]
                assert list(map(int, line[9:])) == counts
    assert not errors, errors


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("edge", type=Path)
    parser.add_argument("--page", type=Path, default=PAGE)
    parser.add_argument("--weights-only", action="store_true")
    args = parser.parse_args()
    data = payload(double=not args.weights_only)
    assert render(data) == args.page.read_bytes()
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375, 320):
            page = browser.new_page(
                viewport={"width": width, "height": 920}, offline=True
            )
            verify(page, args.page, data)
            page.close()
            print(width, len(data) * len(PAIRS) * 2 * GRID, "CSV rows verified")
        browser.close()
