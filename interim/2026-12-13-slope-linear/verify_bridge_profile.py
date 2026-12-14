"""Exercise the standalone equilibrium plots and exported full-precision data offline."""

import argparse
import csv
from pathlib import Path

from bridge_profile import PAGE, collect, render
from playwright.sync_api import sync_playwright


def verify(page, data, width, shots):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.set_viewport_size({"width": width, "height": 880})
    page.goto(PAGE.as_uri())
    page.wait_for_selector("svg circle", timeout=5000)
    if shots:
        page.screenshot(path=shots / f"profile-{width}.png")
    for mode, group in enumerate(data):
        page.locator("nav button").nth(mode).click()
        rows = group["points"]
        displayed = len([r for r in rows if r[5] is not None])
        assert page.locator("svg circle").count() == displayed + 1
        assert page.locator("tbody tr").count() == len(rows)
        assert ("上限を超えたため中止" in page.inner_text("#explain")) == bool(
            group.get("interrupted")
        )
        assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
        if not group.get("projection"):
            page.check("#focus")
            assert 1 < page.locator("svg circle").count() < displayed + 1
        page.locator("tbody button").first.click()
        assert (
            page.locator("tbody button").first.get_attribute("aria-pressed") == "true"
        )
        assert str(rows[0][2]).rstrip("0").rstrip(".") + " 倍" in page.inner_text(
            "#detail"
        )
        if group.get("projection") and displayed < len(rows):
            missing = next(i for i, row in enumerate(rows) if row[5] is None)
            page.locator("tbody button").nth(missing).click()
            assert "推定値 ―" in page.inner_text("#detail")
        with page.expect_download() as download:
            page.click("#csv")
        with download.value.path().open(encoding="ascii", newline="") as stream:
            table = list(csv.reader(stream))
        assert len(table) == len(rows) + 1 and len(table[0]) == 7
        for row, cells in zip(rows, table[1:], strict=True):
            assert row == [
                c if i == 3 else float(c) if c else None for i, c in enumerate(cells)
            ]
    assert not errors, errors
    print(width, "verified", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    cli.add_argument("--shots", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("assertions required")
    data = collect()
    assert render(data) == PAGE.read_bytes()
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 820, 375, 320):
            page = browser.new_page(offline=True)
            verify(page, data, width, args.shots)
            page.close()
        browser.close()
