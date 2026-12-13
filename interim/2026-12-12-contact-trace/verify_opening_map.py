"""Verify every open-probe count and interaction in the offline partial opening viewer."""

import argparse
from pathlib import Path

from playwright.sync_api import sync_playwright

HERE = Path(__file__).resolve().parent


def verify(page, width, preview):
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.set_viewport_size({"width": width, "height": 980})
    page.goto((HERE / "opening-map.html").as_uri())
    assert page.locator("#step").inner_text() == "増分 3547"
    assert page.locator("#counts").inner_text().endswith("0 / 72")
    assert page.locator("#estimate").inner_text() == "0.0000%"
    assert page.locator("#area").inner_text() == "5.5442%"
    assert page.evaluate("""() => ['plus','minus'].every(side =>
      data[side].length === 182 && data[side].every(row=>
        data.points.filter(([x,y])=>gap(x,y,row)>0).length === row.probes))""")
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    if preview:
        page.screenshot(path=preview / f"opening-{width}.png", full_page=True)
    field = page.locator("#map")
    field.focus()
    before = page.locator("#measure").inner_text()
    page.keyboard.press("ArrowLeft")
    assert before != page.locator("#measure").inner_text()
    field.click(position={"x": 30, "y": 50})
    assert before != page.locator("#measure").inner_text()
    page.locator("#probes").uncheck()
    page.locator("#probes").check()
    page.locator('[data-step="3550"]').click()
    assert page.locator("#estimate").inner_text() == "21.7669%"
    assert page.locator("#counts").inner_text().endswith("8 / 72")
    page.locator("#side").select_option("minus")
    assert page.locator("#step").inner_text() == "増分 3550"
    page.locator('[data-step="3607"]').click()
    assert page.locator("#counts").inner_text().endswith("72 / 72")
    assert page.locator("#estimate").inner_text() == "100.0000%"
    assert "接触しています" in page.locator("#note").inner_text()
    for stage, n in (("open", 10), ("recontact", 10), ("reload", 71), ("return", 91)):
        page.locator("#stage").select_option(stage)
        assert page.locator("#range").get_attribute("max") == str(n - 1)
        page.locator("#range").focus()
        page.keyboard.press("End")
        assert page.locator("#next").is_disabled()
        page.locator("#back").click()
        assert page.locator("#next").is_enabled()
        page.locator("#curve").click(position={"x": 42, "y": 50})
        assert page.locator("#back").is_disabled()
        assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    with page.expect_download() as download:
        page.locator("#save").click()
    assert download.value.path().read_bytes() == (HERE / "opening.csv").read_bytes()
    assert not errors, errors
    print(width, "px, 364 frames, 26,208 probe signs, exact CSV")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("browser", type=Path)
    parser.add_argument("--preview", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise ValueError("enable assertions")
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=args.browser, headless=True)
        for w in (1280, 375):
            tab = browser.new_page(offline=True)
            verify(tab, w, args.preview)
            tab.close()
        browser.close()
