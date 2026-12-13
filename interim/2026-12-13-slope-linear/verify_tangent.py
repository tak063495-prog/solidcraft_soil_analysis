"""Navigate the local map offline and validate every column of the exported table."""

import argparse
import csv
import json
from pathlib import Path

from playwright.sync_api import sync_playwright
from tangent_view import DATA


def verify(page, width, shots):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on(
        "request",
        lambda req: (
            errors.append(req.url) if req.url.startswith(("http:", "https:")) else None
        ),
    )
    page.goto((DATA / "index.html").as_uri())
    rows = json.loads(page.locator("#data").text_content())
    assert len(rows) == page.locator("polygon[data-index]").count() == 1600
    field = page.locator("#cell")
    assert (
        field.input_value() == "792" and "21384" in page.locator("#peak").inner_text()
    )
    assert "せん断面 → 弾性" in page.locator("#path").inner_text()
    if shots:
        page.screenshot(path=shots / f"chart-{width}.png", full_page=True)
    before = page.locator("#chart").get_attribute("viewBox")
    page.locator("#zoom").click()
    assert page.locator("#chart").get_attribute("viewBox") != before
    if shots:
        page.locator("#chart").screenshot(path=shots / f"zoom-{width}.png")
    field.fill("4660")
    field.press("Enter")
    assert "125825" in page.locator("#peak").inner_text()
    assert "弾性 → せん断面" in page.locator("#path").inner_text()
    for key in ("changed", "width", "delta"):
        page.locator("#metric").select_option(key)
        assert field.input_value() == "4660"
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
        top = max(rows, key=lambda r: abs(r[key]))
        assert str(top["first"]) in page.locator("#list button").first.inner_text()
        page.locator("#next").click()
        assert "8–14" in page.locator("#range").inner_text()
        page.locator("#prev").click()
        assert page.locator("#prev").is_disabled()
    page.locator("#list button").first.click()
    assert field.input_value() == "792"
    page.locator("#zoom").click()
    assert page.locator("#chart").get_attribute("viewBox") == before
    page.locator("#chart").click()
    assert field.input_value() != "792"
    field.fill("4799")
    field.press("Enter")
    assert "4797–4799" in page.locator("#label").inner_text()
    field.fill("4800")
    field.press("Enter")
    assert "4797–4799" in page.locator("#label").inner_text()
    with page.expect_download() as download:
        page.locator("#csv").click()
    with download.value.path().open(encoding="utf8", newline="") as f:
        data = list(csv.reader(f))
    assert len(data) == 1601 and len(set(data[0])) == 18
    for r, c in zip(rows, data[1:], strict=True):
        assert list(map(float, c)) == [
            r["first"],
            r["first"] + 2,
            *r["xz"],
            r["delta"],
            r["changed"],
            r["width"],
            r["peak"],
            r["peak_delta"],
            *r["xyz"],
            *r["path"],
        ]
    assert not errors, errors
    print(width, "three fields, selection, zoom, rankings and 1600 rows verified")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    cli.add_argument("--shots", type=Path)
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375, 320):
            page = browser.new_page(
                offline=True, viewport={"width": width, "height": 900}
            )
            page.set_default_timeout(6000)
            verify(page, width, args.shots)
            page.close()
        browser.close()
