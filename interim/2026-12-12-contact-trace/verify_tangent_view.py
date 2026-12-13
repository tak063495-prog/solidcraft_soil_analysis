"""Exercise each side, quadrature, phase, exported series and peak offline."""

import argparse
import base64
import csv
from pathlib import Path

import numpy as np
from playwright.sync_api import sync_playwright
from tangent_view import OUTPUT, render, series

EDGES = [0, 512, 1024, 1536, 2048, 3072, 3644, 4156]


def verify(page, width, rows, shots):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.goto(OUTPUT.as_uri())
    if shots:
        page.screenshot(path=shots / f"tangent-{width}.png", full_page=True)
    for key, row in rows.items():
        side, rule = key.split("_")
        page.locator("#side").select_option(side)
        page.locator("#rule").select_option(rule)
        fixed = np.frombuffer(base64.b64decode(row["fixed"]), dtype="<f8")
        balanced = (
            np.frombuffer(base64.b64decode(row["balanced"]), dtype="<f8")
            if "balanced" in row
            else None
        )
        for j in range(8):
            page.locator("#phase").select_option(index=j)
            lo, hi = (EDGES[j - 1], EDGES[j]) if j else (0, 4156)
            peak = lo + fixed[lo:hi].argmax() + 1
            assert int(page.locator("#step").input_value()) == peak
            assert page.locator("#legend").is_visible() == (balanced is not None)
            assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
            if j in (0, 6):
                page.locator("#chart").click(position={"x": 51, "y": 40})
                assert int(page.locator("#step").input_value()) == lo + 1
                page.locator("#step").press("ArrowRight")
                assert int(page.locator("#step").input_value()) == lo + 2
                page.locator("#peak").click()
                assert int(page.locator("#step").input_value()) == peak
                with page.expect_download() as download:
                    page.locator("#save").click()
                with download.value.path().open(encoding="utf-8-sig", newline="") as f:
                    records = list(csv.reader(f))[1:]
                assert len(records) == hi - lo
                for i, r in enumerate(records, lo):
                    assert (
                        r[0] == side
                        and int(r[1]) == row["points"]
                        and int(r[3]) == i + 1
                    )
                    assert float(r[4]) == fixed[i]
                    assert (
                        (float(r[5]) == balanced[i])
                        if balanced is not None
                        else r[5] == ""
                    )
    assert not errors, errors
    print(width, 80, "phase checks and 20 CSV files")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("--shots", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    rows = series()
    assert render(rows) == OUTPUT.read_bytes()
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=args.browser, headless=True)
        for width in (1280, 375):
            page = browser.new_page(
                offline=True, viewport={"width": width, "height": 900}
            )
            verify(page, width, rows, args.shots)
            page.close()
        browser.close()
