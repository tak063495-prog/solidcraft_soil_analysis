"""Check each history switch, selection, and offline integer CSV download."""

import argparse
from pathlib import Path

from playwright.sync_api import sync_playwright
from slip_view import PAGE, payload, render


def verify(page, width, options, data):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.set_viewport_size({"width": width, "height": 950})
    page.goto(PAGE.as_uri())
    page.wait_for_selector("#field:not(:empty)")
    if options.shots:
        page.screenshot(path=options.shots / f"history-{width}.png", full_page=True)

    def layout():
        assert not errors, errors
        assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")

    layout()
    page.locator("#plot").scroll_into_view_if_needed()
    page.click("#plot", position={"x": 43, "y": 80})
    assert page.input_value("#row") == "1"
    assert page.is_disabled("#prev")
    page.click("#next")
    assert page.input_value("#row") == "2"
    page.fill("#row", "99999")
    page.locator("#row").press("Tab")
    assert page.input_value("#row") == "4156" and page.is_disabled("#next")
    page.select_option("#range", "anchors")
    page.fill("#row", "1")
    page.locator("#row").press("Tab")
    assert page.input_value("#row") == "8"
    page.click("#stage_4")
    assert page.input_value("#range") == "stage_4"
    assert page.get_attribute("#stage_4", "aria-pressed") == "true"
    page.locator("#seek").press("Home")
    assert page.input_value("#row") == "2049"
    page.locator("#seek").press("End")
    assert page.input_value("#row") == "3072"
    page.locator("summary").click()
    layout()
    for name, entry in data.items():
        side, depth = name[:-1], name[-1]
        page.select_option("#side", side)
        page.select_option("#depth", depth)
        header, *raw = entry["csv"].splitlines()
        for k, (n, f, s, m) in entry["groups"].items():
            if width != 1280 and k not in ("stage_0", "all", "stage_6"):
                continue
            page.select_option("#range", k)
            for target, v in (("field", f), ("signed", s)):
                assert page.inner_text("#" + target) == (
                    "—" if v is None else f"{v / 1e7:.7f}%"
                )
            assert page.inner_text("#count") == f"{m:,} / {n:,}"
            layout()
            if width == 1280:
                with page.expect_download() as download:
                    page.click("#save")
                file = download.value
                assert file.suggested_filename == f"C02_{side}_{depth}_{k}.csv"
                selected = [
                    r
                    for r in raw
                    if k == "all"
                    or (k == "anchors" and r.split(",")[3] == "1")
                    or k == "stage_" + r.split(",")[2]
                ]
                assert len(selected) == n
                assert (
                    file.path().read_bytes()
                    == ("\n".join([header, *selected, ""])).encode()
                )
    layout()
    print(width, "verified", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("--shots", type=Path)
    options = cli.parse_args()
    if not __debug__ or PAGE.read_bytes() != render():
        raise ValueError("need assertions and current report")
    data = payload()
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=options.browser, headless=True)
        for width in (1280, 820, 375, 320):
            page = browser.new_page(offline=True)
            verify(page, width, options, data)
            page.close()
        browser.close()
