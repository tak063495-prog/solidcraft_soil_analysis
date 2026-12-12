"""Check the offline diagram against its CSV on a desktop and a phone viewport."""

import argparse
import csv
import math
from pathlib import Path

from playwright.sync_api import sync_playwright


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream))


def check(page, folder, screenshots):
    page.goto((folder / "index.html").as_uri())
    original = rows(folder / "stress.csv")
    stages = len({row[0] for row in original[1:]})
    n = (len(original) - 1) // stages
    peak = max(original[1:], key=lambda r: float(r[13]))
    assert page.locator("#pid").input_value() == peak[1]
    assert page.locator("#stage").input_value() == peak[0]
    assert page.locator("#history tr").count() == stages
    assert page.locator("#rank tr").count() == 7
    for width in (1280, 375):
        page.set_viewport_size({"width": width, "height": 940})
        if screenshots:
            page.screenshot(
                path=str(screenshots / f"{folder.name}-{width}.png"), full_page=True
            )
        assert not page.evaluate("document.documentElement.scrollWidth > innerWidth")
        page.locator("#back").click()
        page.locator("#next").click()
        assert page.locator("#stage").input_value() == peak[0]
        for s in range(stages):
            page.locator("#history button").nth(s).click()
            assert page.locator("#stage").input_value() == str(s)
            assert page.locator("#graph circle").count() == stages
            assert page.locator("#graph .segment").count() == stages - 1
            assert page.locator("#graph .surface").count() == 1
            current = original[1 + n * s : 1 + n * (s + 1)]
            for key, metric in (
                ("pc", lambda r: -float(r[13])),
                ("yield", lambda r: abs(float(r[15]))),
                ("strain", lambda r: -float(r[16])),
            ):
                first = min(current, key=metric)
                page.locator("#pointList").select_option(key)
                assert page.locator("#rank button").first.inner_text() == first[1]
                if key == "strain":
                    page.locator("#rank button").first.click()
                else:
                    page.locator("#max" if key == "pc" else "#near").click()
                assert page.locator("#pid").input_value() == first[1]
                assert page.locator("#history tr[aria-current=true]").count() == 1
                assert page.locator("#rank tr[aria-current=true]").count() == 1
                values = page.locator(
                    "#history tr[aria-current=true] td"
                ).all_inner_texts()
                assert abs(float(values[3]) - float(first[13])) <= 0.00501
                assert abs(float(values[4]) - 100 * float(first[16])) <= 0.000051
        page.locator("#pid").fill("99999999")
        page.locator("#pid").press("Enter")
        assert page.locator("#notice").inner_text()
        page.locator("#pid").fill(peak[1])
        page.locator("#pid").press("Enter")
        assert not page.locator("#notice").inner_text()
        page.locator("#stage").select_option(peak[0])
    with page.expect_download() as event:
        page.locator("#csv").click()
    exported = rows(event.value.path())
    assert original[0] == exported[0]
    for a, b in zip(original[1:], exported[1:], strict=True):
        for x, y in zip(a, b, strict=True):
            assert (x == y == "") or (math.isfinite(float(y)) and float(x) == float(y))
    print(folder.name, stages, n, len(exported) - 1, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--browser", type=Path, required=True)
    parser.add_argument("--screens", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("enable assertions")
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.browser, headless=True)
        ctx = browser.new_context(offline=True)
        errors = []
        for name in ("all", "lower", "upper"):
            page = ctx.new_page()
            page.on("pageerror", lambda e: errors.append(str(e)))
            check(page, args.output.resolve() / name, args.screens)
            page.close()
            assert not errors, errors
        browser.close()
