"""Exercise all metric selections, windows and CSV rows in offline Edge."""

import argparse
import csv
import json
from pathlib import Path

from matched_view import GRID, HERE, checked_data, render
from playwright.sync_api import sync_playwright


def check(page, width):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    path = HERE / "matched.html"
    page.goto(path.as_uri())
    data = json.loads(page.locator("#data").text_content())
    assert render(checked_data(data["counts"])) == path.read_bytes()
    assert page.locator("#field option").count() == 10 and not errors, errors
    assert "反力" in page.locator("#field option:checked").inner_text()
    assert "標本 7 /" in page.locator("#cursor").inner_text()
    page.locator("#plot").click(position={"x": 73, "y": 46})
    assert int(page.locator("#sample").input_value()) <= 2
    for i, item in enumerate(data["rows"]):
        page.locator("#field").select_option(str(i))
        assert page.locator("#cards .fail").count() == int(
            not item["metrics"][1]["meets"]
        )
        page.locator("#window").select_option("focus")
        for value in ("focus", "all"):
            page.locator("#window").select_option(value)
            slider = page.locator("#sample")
            slider.press("End")
            bound = int(slider.get_attribute("max"))
            assert int(slider.input_value()) == bound
            assert f"標本 {bound} /" in page.locator("#cursor").inner_text()
            assert not page.evaluate(
                "document.documentElement.scrollWidth > innerWidth"
            )
        page.locator("#worst").click()
        assert int(slider.input_value()) == item["worst_sample"]
        with page.expect_download() as pending:
            page.locator("#csv").click()
        download = pending.value
        assert download.suggested_filename == f"c01-{item['stage']}-{item['field']}.csv"
        with download.path().open(newline="", encoding="utf8") as stream:
            rows = list(csv.reader(stream))
        assert len(rows) == 1 + GRID
        for j, (line, ref) in enumerate(zip(rows[1:], item["samples"], strict=True)):
            assert line[:2] == [item["stage"], item["field"]]
            assert list(map(int, line[3:5])) == [
                j + 1,
                data["counts"][item["stage"]][j],
            ]
            assert list(map(float, line[5:])) == ref + [ref[1] - ref[0]]
    assert not errors, errors
    print(width, len(data["rows"]) * GRID, "CSV rows verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("edge", type=Path)
    a = parser.parse_args()
    with sync_playwright() as driver:
        browser = driver.chromium.launch(executable_path=a.edge, headless=True)
        for width in (1280, 375):
            page = browser.new_page(
                viewport={"width": width, "height": 860},
                device_scale_factor=2,
                offline=True,
            )
            check(page, width)
            page.close()
        browser.close()
