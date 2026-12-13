"""Check recontact units, selectors, peak search and complete CSVs offline."""

import argparse
import csv
import json
import math
from pathlib import Path

from local_work_view import COLUMNS, GRID, HERE, LEVELS, POINTS, render, sha
from playwright.sync_api import sync_playwright


def numeric(s):
    return float(s.replace("−", "-"))


def verify(browser, path, width, density):
    errors = []
    page = browser.new_page(
        viewport={"width": width, "height": 850},
        device_scale_factor=density,
        offline=True,
    )
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.goto(path.as_uri())
    data = json.loads(page.locator("#data").text_content())
    assert render(data) == path.read_bytes()
    assert data["report_sha256"] == sha(HERE / "local-work.json")
    assert data["start"] == 234 and data["end"] == GRID
    assert len(data["comparisons"]) == page.locator("#table tr").count() == 2
    assert page.locator("#point option").count() == POINTS
    assert page.locator("#bars button").count() == GRID - data["start"] + 1
    assert page.locator("#point").input_value() == "11"
    for n in LEVELS:
        page.select_option("#level", str(n))
        records = data["levels"][str(n)]
        for k in range(5):
            page.select_option("#field", str(k))
            page.locator("#peak").click()
            i = int(page.locator("#point").input_value())
            j = int(page.locator("#sample").input_value()) - data["start"]
            v = records[j][i][k]
            assert abs(v) == max(abs(row[k]) for frame in records for row in frame)
            bars = page.locator("#bars button")
            assert bars.nth(j).get_attribute("aria-pressed") == "true"
            assert math.isclose(
                numeric(page.locator("#chosen").inner_text().split()[-2]),
                v,
                rel_tol=6e-4,
                abs_tol=5.01e-6,
            )
            assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
            page.select_option("#point", "11")
            bars.nth(1).click()
            assert page.locator("#sample").input_value() == "235"
            for idx, key in enumerate(("work", "pressure", "mean")):
                assert math.isclose(
                    numeric(page.locator("#" + key).inner_text()),
                    records[1][11][idx],
                    rel_tol=6e-4,
                    abs_tol=5.01e-6,
                )
            page.select_option("#sample", "256")
            assert bars.last.get_attribute("aria-pressed") == "true"
        with page.expect_download() as download:
            page.locator("#save").click()
        assert download.value.suggested_filename == f"c01-work-{n}.csv"
        with download.value.path().open(encoding="utf8", newline="") as stream:
            reader = csv.reader(stream)
            assert next(reader) == ["level", "sample", "point", *COLUMNS]
            for j, frame in enumerate(records, data["start"]):
                for i, row in enumerate(frame):
                    values = next(reader)
                    assert (
                        list(map(int, values[:3])) == [n, j, i]
                        and list(map(float, values[3:])) == row
                    )
            assert next(reader, None) is None
    assert not errors, errors
    print("local work verified", width, density)
    page.close()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("edge", type=Path)
    args = p.parse_args()
    with sync_playwright() as driver:
        browser = driver.chromium.launch(executable_path=args.edge, headless=True)
        for w, density in ((1280, 1), (375, 2)):
            verify(browser, HERE / "local-work.html", w, density)
        browser.close()
