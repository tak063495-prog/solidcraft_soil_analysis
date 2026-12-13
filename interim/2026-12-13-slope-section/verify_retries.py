"""Optional offline UI check against the full 298-trial Aitken example."""

import argparse
from pathlib import Path

from playwright.sync_api import sync_playwright


def verify(browser, url, width, capture):
    page = browser.new_page(viewport={"width": width, "height": 930}, offline=True)
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.goto(url + "#298")
    panel = page.locator("#retryPanel")
    assert panel.is_visible(), errors
    assert "最終観測" in page.locator("#force").inner_text()
    assert "35 / 35" in page.locator("#force").inner_text()
    assert "58,076" in page.locator("#retryCost").inner_text()
    table = panel.locator("tbody tr")
    assert table.count() == 3
    assert [r.locator("td").nth(1).inner_text() for r in table.all()] == [
        "1.225",
        "1.586",
        "3.38",
    ]
    assert page.locator("#retryCurve polyline").count() == 3
    page.locator("#tail").check()
    assert page.locator("#retryCurve polyline").evaluate_all(
        "(lines)=>lines.every(p=>p.points.length===16)"
    )
    if capture:
        panel.screenshot(path=str(capture / f"retries-{width}.png"))
    page.select_option("#filter", "newton")
    assert page.locator("#list tr").count() == 3
    assert "※" in page.locator("#list tr").first.inner_text()
    table.first.press("Enter")
    assert page.locator("#number").input_value() == "296"
    assert table.first.get_attribute("aria-current") == "true"
    page.locator("#prev").click()
    assert panel.is_hidden()
    assert "最終観測" not in page.locator("#force").inner_text()
    page.select_option("#filter", "gmres")
    assert page.locator("#list tr").count() == 5
    page.locator("#list tr").last.click()
    assert page.locator("#limitNote").is_visible()
    assert panel.is_visible() and table.count() == 2
    assert "GMRES" in table.first.inner_text()
    page.locator("#latest").click()
    assert page.locator("#number").input_value() == "298"
    assert page.locator("#filter").input_value() == "all"
    assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    assert not errors, errors
    print("verified", width)
    page.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("browser")
    parser.add_argument("--capture", type=Path)
    args = parser.parse_args()
    url = (
        Path(__file__)
        .resolve()
        .with_name("aitken-72")
        .joinpath("progress.html")
        .as_uri()
    )
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.browser, headless=True)
        for width in (1280, 375):
            verify(browser, url, width, args.capture)
        browser.close()
