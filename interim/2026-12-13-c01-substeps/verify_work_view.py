"""Inspect every resolution, work quantity, and opening in the packaged view."""

import argparse
import csv
import json
import math
from pathlib import Path

from playwright.sync_api import sync_playwright
from work_view import PAGE, payload, render


def verify(page):
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.goto(PAGE.as_uri())
    data = payload()
    assert json.loads(page.locator("#source").text_content()) == data
    for route, results in data.items():
        page.locator("#route").select_option(route)
        for pair, group in results.items():
            page.locator("#pair").select_option(pair)
            for kind in ("density", "integral"):
                page.locator("#kind").select_option(kind)
                assert not page.evaluate(
                    "document.documentElement.scrollWidth > innerWidth"
                )
                assert page.locator("#cards .down").count() == 1
                assert page.locator("#cards .up").count() == 1
                assert page.locator("#chart button").count() == len(group["points"])
                key = max(group["points"], key=lambda p: abs(p[kind][2]))
                assert (
                    int(page.locator("#chart [aria-pressed=true]").inner_text())
                    == key["grid"]
                )
                bars = page.locator("#chart button").evaluate_all(
                    """rows=>rows.map(row=>Array.from(row.querySelectorAll('i')).map(i=>[parseFloat(i.style.left),parseFloat(i.style.width)]))"""
                )
                limits = [
                    max(abs(p) for p in series)
                    for series in zip(
                        *[(q["slip"], *q[kind][2:]) for q in group["points"]],
                        strict=True,
                    )
                ]
                for bar, entry in zip(bars, group["points"], strict=True):
                    for (x, w), value, limit in zip(
                        bar, [entry["slip"], *entry[kind][2:]], limits, strict=True
                    ):
                        assert math.isclose(w, 50 * abs(value) / limit, abs_tol=6e-5)
                        assert math.isclose(
                            x, 50 - w if value < 0 else 50, abs_tol=6e-5
                        )
                page.locator("#chart button").first.click()
                assert page.locator("#prev").is_disabled()
                page.locator("#next").click()
                assert (
                    int(page.locator("#chart [aria-pressed=true]").inner_text())
                    == group["points"][1]["grid"]
                )
                with page.expect_download() as download:
                    page.locator("#csv").click()
                with download.value.path().open(encoding="utf8", newline="") as f:
                    heading, *rows = csv.reader(f)
                assert heading[-1] == "observed_" + (
                    "kpa_m_squared" if kind == "density" else "j_squared"
                )
                for point, record in zip(group["points"], rows, strict=True):
                    assert list(map(float, record)) == [
                        point["grid"],
                        point["slip"],
                        point["reaction"],
                        *point[kind],
                    ]
    assert not errors, errors
    print("12 views verified", page.viewport_size)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("edge", type=Path)
    args = parser.parse_args()
    assert PAGE.read_text(encoding="utf8") == render()
    with sync_playwright() as driver:
        browser = driver.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375):
            page = browser.new_page(
                viewport={"width": width, "height": 820}, offline=True
            )
            verify(page)
            page.close()
        browser.close()
