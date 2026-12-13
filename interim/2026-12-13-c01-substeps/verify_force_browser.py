"""Exercise all C-01 intervals and check the offline export independently."""

import argparse
import csv
import json
from pathlib import Path

from force_history import HISTORY, PAGE, render
from playwright.sync_api import sync_playwright


def verify(page):
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    assert render().encode() == PAGE.read_bytes()
    page.goto(PAGE.as_uri())
    routes = json.loads(HISTORY.read_bytes())["routes"]
    with page.expect_download() as download:
        page.locator("#csv").click()
    assert download.value.suggested_filename == "c01-recontact-y.csv"
    with download.value.path().open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 2272
    count = 0
    for key, pct, peak in (
        ("opening-80", 80, 236),
        ("opening-90", 90, 239),
        ("original", 100, 241),
    ):
        page.select_option("#route", key)
        h = routes[key]
        assert page.locator("#now").inner_text() == f"{peak} / 256"
        assert page.locator("#sites circle").count() == 32
        assert page.locator("#bars button").count() == len(h["rows"])
        total = 0
        for j, r in enumerate(h["rows"]):
            count += 1
            page.locator("#bars button").nth(j).click()
            assert page.locator("#now").inner_text() == f"{r['grid']} / 256"
            assert page.locator("#prev").is_disabled() == (j == 0)
            assert page.locator("#next").is_disabled() == (r["grid"] == 256)
            assert (
                page.locator("#counts tr").evaluate_all(
                    "rows=>rows.map(r=>Array.from(r.cells).slice(1).map(c=>Number(c.textContent)))"
                )
                == r["attempts"]
            )
            row_total = 0
            for i, (x, y) in enumerate(h["xy_m"]):
                item = rows.pop(0)
                a, b = [v[i] for v in r["slip_mn2"]]
                row_total += a - b
                assert list(map(float, item.values())) == [
                    pct,
                    r["grid"],
                    i,
                    x,
                    y,
                    h["first"][i],
                    a,
                    b,
                    a - b,
                    *r["y_mn"],
                    *(num for pair in r["attempts"] for num in pair),
                ]
            assert (
                abs(float(page.locator("#amount").inner_text().split()[0]) - row_total)
                < 0.000051
            )
            total += row_total
        assert abs(float(page.locator("#overall").inner_text()) - total) < 0.000051
        page.locator("#largest").click()
        assert page.locator("#now").inner_text() == f"{peak} / 256"
    assert not rows and count == 71
    assert page.locator("#pointSelect").input_value() == "5"
    page.set_viewport_size({"width": 375, "height": 812})
    for j in range(32):
        p = page.locator("#sites circle").nth(j)
        p.click()
        assert p.get_attribute("aria-pressed") == "true"
        assert page.locator("#pointSelect").input_value() == str(j)
        a, b = [values[j] for values in h["rows"][peak - h["first_grid"]]["slip_mn2"]]
        assert (
            abs(float(page.locator("#pointDelta").inner_text().split()[0]) - (a - b))
            < 0.000051
        )
    page.select_option("#pointSelect", "5")
    page.locator("#bars button").first.click()
    assert "未接触" in page.locator("#phase").inner_text()
    page.locator("#next").click()
    page.locator("#next").click()
    assert "最初の接触区間" in page.locator("#phase").inner_text()
    page.locator("#sites circle").nth(0).press("Enter")
    assert page.locator("#pointSelect").input_value() == "0"
    for width in (320, 375, 820, 1280):
        page.set_viewport_size({"width": width, "height": 800})
        for key in routes:
            page.select_option("#route", key)
            assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    assert not errors, errors
    print("Verified 71 intervals, 32 selectable sites and 2272 CSV rows.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    args = cli.parse_args()
    with sync_playwright() as client:
        browser = client.chromium.launch(executable_path=args.browser, headless=True)
        verify(
            browser.new_page(
                offline=True,
                viewport={"width": 1280, "height": 920},
                device_scale_factor=2,
            )
        )
        browser.close()
