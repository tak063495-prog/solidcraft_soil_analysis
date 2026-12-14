"""Verify the offline slip map against every early increment and event."""

import argparse
from pathlib import Path

from playwright.sync_api import sync_playwright
from probe_view import FIRST, LAST, PAGE, payload, render


def check(page, width, data):
    errors = []
    page.on("pageerror", lambda err: errors.append(str(err)))
    page.goto(PAGE.as_uri())
    for side, row in data["sides"].items():
        page.locator("#side").select_option(side)
        observed = page.evaluate("""()=>{
            let results=[];
            const slider=document.querySelector("#time");
            for(let n=Number(slider.min);n<=Number(slider.max);n++){
              slider.value=n;
              slider.dispatchEvent(new Event('input'));
              results.push([Array.from(document.querySelectorAll('#map [data-id]')).map(x=>x.getAttribute('class')),
                        Array.from(document.querySelectorAll('#readout strong')).map(x=>Number(x.textContent)),
                        document.documentElement.scrollWidth>innerWidth]);
            }
            return results;
        }""")
        for i, (classes, counts, overflow) in enumerate(observed):
            n = i + FIRST
            seen = [[t <= n for t in p["first_sliding"]] for p in row["probes"]]
            assert classes == [
                "seen" if all(s) else "mixed" if any(s) else "waiting" for s in seen
            ]
            assert counts == [sum(s) for s in zip(*seen, strict=True)] + [
                row["steps"][i][4]
            ]
            assert not overflow, (width, side, n)
        assert len(observed) == LAST - FIRST + 1
        page.locator("#time").press("Home")
        assert page.locator("#prev").is_disabled()
        page.locator("#next").click()
        assert page.locator("#time").input_value() == "830"
        page.locator("[data-at='909']").click()
        assert page.locator("#map .mixed").get_attribute("data-id") == "58"
        page.locator("#map [data-id='38']").click()
        page.locator("#jump").click()
        assert page.locator("#time").input_value() == "839"
        assert page.locator("#map .seen").count() == 1
        for button, event in zip(
            page.locator("#events button").all(), row["switches"], strict=True
        ):
            button.click()
            assert int(page.locator("#point").input_value()) == event["point"]
    assert not errors, errors
    print(width, "all increments and switches verified")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    data = payload()
    assert render(data) == PAGE.read_bytes()
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375, 320):
            page = browser.new_page(
                viewport={"width": width, "height": 900}, offline=True
            )
            check(page, width, data)
            page.close()
        browser.close()
