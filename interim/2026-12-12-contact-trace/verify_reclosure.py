"""Exercise all C-02 directions, metric choices and saved reclosure decisions offline."""

import argparse
import csv
from pathlib import Path

from playwright.sync_api import sync_playwright
from shift_report import OUT, compare, load
from shift_view import PAGE, REVERSAL, render


def inspect(page, width, series, report, preview, reversal=False):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on(
        "request",
        lambda r: errors.append(r.url) if not r.url.startswith("file:") else None,
    )
    path = REVERSAL if reversal else PAGE
    page.goto(path.resolve().as_uri())
    if preview:
        page.screenshot(path=preview / f"{path.stem}-{width}.png", full_page=True)
    for side, rows in series.items():
        page.select_option("#side", side)
        stats = report["sides"][side]
        for j, key in enumerate(("field", "signed")):
            page.select_option("#metric", str(j))
            passed = stats["groups"]["all"][key + "_bounded"]
            ranges = stats["gains_" + key]
            assert page.inner_text("#passed") == f"{passed:,} 件"
            assert page.inner_text("#pending") == f"{3327 - passed:,} 件"
            assert (
                page.inner_text("#gain") == f"{sum(b - a + 1 for a, b in ranges):,} 件"
            )
            assert page.locator(".line").count() == 7
            assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
            for start, _ in ranges:
                assert int(page.input_value("#step")) == start
                assert page.inner_text("#change") == "新たに確認"
                assert (
                    page.inner_text("#current")
                    == f"{rows[start - 1][j + 4] / 1e7:.7f}%"
                )
                old = rows[start - 1][j + 2]
                assert page.inner_text("#old") == (
                    "算出保留" if old is None else f"{old / 1e7:.7f}%"
                )
                if reversal:
                    lo, hi = rows[start - 1][j + 6], rows[start - 1][j + 8]
                    assert hi > lo and page.inner_text("#floor").endswith(
                        f"{hi * 1e6 / 2**40:.3f} µm"
                    )
                assert page.locator(".line[aria-pressed=true]").count() == 1
                page.click("#switch")
            line = page.locator(".line")
            for s in range(7):
                first = next(i for i, r in enumerate(rows, 1) if r[0] == s)
                line.nth(s).locator(".name").click()
                assert int(page.input_value("#step")) == first
                assert line.nth(s).get_attribute("aria-pressed") == "true"
            line.first.locator("canvas").click()
            assert 250 < int(page.input_value("#step")) < 265
            assert page.inner_text("#change") == "滑りなし"
            page.press("#slider", "Home")
            assert page.is_disabled("#back")
            page.press("#slider", "End")
            assert page.is_disabled("#next")
            page.fill("#step", "1050")
            page.press("#step", "Tab")
            page.click("#back")
            assert page.inner_text("#old") == page.inner_text("#current")
            page.click("#next")
            assert page.input_value("#step") == "1050"
        if reversal:
            page.select_option("#metric", "0")
            page.click("#example")
            assert (
                page.input_value("#step") == "3200"
                and page.input_value("#metric") == "1"
            )
            assert page.inner_text("#old") == "算出保留"
            assert page.inner_text("#current") != "算出保留"
            assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    page.click("summary")
    with page.expect_download() as event:
        page.click("#csv")
    with event.value.path().open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f)
        assert len(next(reader)) == (12 if reversal else 8)
        for side, rows in series.items():
            for i, row in enumerate(rows, 1):
                fields = next(reader)
                assert fields[:3] == [side, str(i), str(row[0] + 1)]
                assert [int(x) if x else None for x in fields[3:]] == row[1:]
        assert next(reader, None) is None
    assert not errors, errors
    print(width, "4 choices, 7 stages, all gain runs and 8312 CSV rows OK", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("browser", type=Path)
    parser.add_argument("--preview", type=Path)
    parser.add_argument("--reversal", action="store_true")
    args = parser.parse_args()
    view = REVERSAL if args.reversal else PAGE
    if not __debug__ or render(reversal=args.reversal) != view.read_bytes():
        raise ValueError("expected current report and enabled assertions")
    if args.reversal:
        import axis_report

        report, rows = axis_report.compare()
        output = axis_report.OUT
    else:
        report, rows = compare()
        output = OUT
    if report != load(output):
        raise ValueError("wrong report")
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.browser, headless=True)
        for width in (1280, 375, 320):
            page = browser.new_page(
                offline=True, viewport={"width": width, "height": 940}
            )
            inspect(page, width, rows, report, args.preview, args.reversal)
            page.close()
        browser.close()
