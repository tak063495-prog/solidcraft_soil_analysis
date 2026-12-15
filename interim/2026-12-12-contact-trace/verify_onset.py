"""Check the four C-02 comparisons and every exported interval offline."""

import argparse
import csv
from pathlib import Path

from playwright.sync_api import sync_playwright
from radial_report import METRICS, PAGE, compare, render, status


def inspect(page, width, series, preview):
    errors = []
    page.on("pageerror", lambda error: errors.append(str(error)))
    page.on(
        "request",
        lambda request: (
            errors.append(request.url) if not request.url.startswith("file:") else None
        ),
    )
    page.goto(PAGE.resolve().as_uri())
    assert page.input_value("#step") == "832"
    if preview:
        page.screenshot(path=preview / f"onset-{width}.png", full_page=True)
    names = {"within": "基準以内", "exceeds": "基準超過", "unknown": "判定保留"}
    csv_rows = []
    for side, rows in series.items():
        page.select_option("#side", side)
        for j, key in enumerate(METRICS, 1):
            page.select_option("#mode", key)
            expected = []
            for row in rows:
                old, lo, hi = row[j]
                tag = status(lo, hi)
                if tag == "exceeds":
                    expected.append(row[0])
                csv_rows.append(
                    [side, key, str(row[0]), str(old), str(lo), str(hi), tag]
                )
            assert page.inner_text("#ok") == f"{len(rows) - len(expected)} 件"
            assert page.inner_text("#bad") == f"{len(expected)} 件"
            assert page.inner_text("#pending") == "0 件"
            assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
            buttons = page.locator("#steps button")
            assert [int(s) for s in buttons.all_text_contents()] == expected
            buttons.last.click()
            assert page.input_value("#step") == str(expected[-1])
            page.check("#zoom")
            assert "0.15%" in page.inner_text("#caption")
            page.locator("#plot").click()
            assert 864 <= int(page.input_value("#step")) <= 876
            page.press("#slider", "Home")
            assert page.is_disabled("#prev")
            page.press("#slider", "End")
            assert page.is_disabled("#next")
            page.click("#prev")
            assert page.input_value("#step") == "920"
            for i in (830, 832, 842, 864, 921):
                page.fill("#step", str(i))
                page.press("#step", "Tab")
                old, lo, hi = rows[i - 830][j]
                assert page.inner_text("#status") == names[status(lo, hi)]
                for name, value in (("prior", old), ("low", lo), ("high", hi)):
                    assert page.inner_text("#" + name) == f"{value / 1e7:.7f}%"
            page.uncheck("#zoom")
    with page.expect_download() as download:
        page.click("#csv")
    with download.value.path().open(encoding="ascii", newline="") as stream:
        data = csv.reader(stream)
        assert next(data) == [
            "side",
            "metric",
            "step",
            "prior_upper_ppb",
            "lower_ppb",
            "upper_ppb",
            "status",
        ]
        assert list(data) == csv_rows
    page.locator("summary").click()
    assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    assert not errors, errors
    print(width, "four views,", len(csv_rows), "CSV rows OK", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    cli.add_argument("--preview", type=Path)
    args = cli.parse_args()
    report, series = compare()
    if not __debug__ or render(report, series) != PAGE.read_bytes():
        raise ValueError("changed onset page or assertions disabled")
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375, 320):
            page = browser.new_page(
                viewport={"width": width, "height": 900}, offline=True
            )
            page.set_default_timeout(5000)
            inspect(page, width, series, args.preview)
            page.close()
        browser.close()
