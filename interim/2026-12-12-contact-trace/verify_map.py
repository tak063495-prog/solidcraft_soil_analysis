"""Verify the saved slip map offline, including both histories at every step."""

import argparse
import json
from pathlib import Path

from map_data import render
from playwright.sync_api import sync_playwright

d = Path(__file__).resolve().parent
cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("browser", type=Path, help="Path to Edge or Chromium")
args = cli.parse_args()
if not __debug__:
    raise RuntimeError("assertions required")
assert render() == (d / "slip-map.html").read_text(encoding="utf8")
with sync_playwright() as p:
    browser = p.chromium.launch(executable_path=args.browser, headless=True)
    page = browser.new_page(offline=True, viewport={"width": 1220, "height": 930})
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.goto((d / "slip-map.html").as_uri())
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    assert page.locator("#field").get_attribute("data-count") == "0"
    assert page.locator("#peak").inner_text().startswith("1.205")
    assert page.locator("#now").inner_text() == "832"
    page.locator("#field").focus()
    old = page.locator("#cursor").inner_text()
    page.keyboard.press("ArrowRight")
    assert old != page.locator("#cursor").inner_text()
    for sign in ("plus", "minus"):
        label = "plus-860" if sign == "plus" else "minus"
        verified = json.loads((d / f"{label}-passive.json").read_bytes())
        page.select_option("#side", value=sign)
        for v in verified["support"]:
            page.locator("#step").fill(str(v["step"]))
            assert int(page.locator("#now").inner_text()) == v["step"]
            count = int(page.locator("#field").get_attribute("data-count"))
            assert v["positive_min"] <= count <= v["positive_max"], (v, count)
        assert page.locator("#next").is_disabled()
    page.set_viewport_size({"width": 375, "height": 844})
    page.locator(".picks button").filter(has_text="848").click()
    assert page.locator("#now").inner_text() == "848"
    page.select_option("#overlay", value="Q10")
    assert page.locator("#field").get_attribute("data-count") == "14"
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    page.select_option("#overlay", value="none")
    assert page.locator("#field").get_attribute("data-count") == "0"
    page.locator("#prev").click()
    assert page.locator("#now").inner_text() == "847"
    assert not errors, errors
    browser.close()
    print("All 53 steps verified.")
