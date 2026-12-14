"""Check each remaining threshold crossing and every reload CSV row offline."""

import argparse
import csv
from pathlib import Path

from energy_report import LOCAL_PAGE, PAGE, compare, render
from playwright.sync_api import sync_playwright


def inspect(page, width, series, preview, target=PAGE):
    errors = []
    page.on(
        "request",
        lambda r: errors.append(r.url) if not r.url.startswith("file:") else None,
    )
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.goto(target.resolve().as_uri())
    if preview:
        page.screenshot(path=preview / f"{target.stem}-{width}.png", full_page=True)
    for side, rows in series.items():
        page.select_option("#side", side)
        missing = [k for k, old, new in rows if new > 1000000]
        gains = [k for k, old, new in rows if new <= 1000000 < old]
        assert str(572 - len(missing)) in page.inner_text("#report")
        assert f"今回 {len(gains)} 件追加" in page.inner_text("#report")
        assert int(page.input_value("#step")) == gains[0]
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
        for k in [missing[0], missing[-1] + 1, 3393]:
            page.click("#jump")
            assert int(page.input_value("#step")) == k
            assert (page.inner_text("#status") == "保留") == (k in missing)
        assert page.is_disabled("#prev")
        page.locator("#plot").click()
        assert abs(int(page.input_value("#step")) - 3439) <= 6
        page.press("#slider", "End")
        assert page.is_disabled("#next")
        for i in [missing[0] - 1, missing[0], missing[-1], missing[-1] + 1]:
            page.fill("#step", str(i))
            page.press("#step", "Tab")
            n, a, b = rows[i - 3393]
            assert (
                n == i
                and page.inner_text("#diff") == f"{a / 1e7:.7f}% → {b / 1e7:.7f}%"
            )
    with page.expect_download() as d:
        page.click("#csv")
    with d.value.path().open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == ["side", "step", "previous_field_ppb", "field_ppb"]
        for side, rows in series.items():
            for row in rows:
                assert next(reader) == [side, *map(str, row)]
        assert next(reader, None) is None
    assert not errors, errors
    print(width, "both sides, boundaries, selection and 186 CSV rows OK")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    cli.add_argument("--preview", type=Path)
    cli.add_argument("--refine", action="store_true")
    args = cli.parse_args()
    report, data = compare(args.refine)
    target = LOCAL_PAGE if args.refine else PAGE
    if not __debug__ or render(report, data, args.refine) != target.read_bytes():
        raise ValueError("changed reload view or assertions disabled")
    with sync_playwright() as driver:
        browser = driver.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375, 320):
            page = browser.new_page(
                viewport={"width": width, "height": 910}, offline=True
            )
            page.set_default_timeout(5000)
            inspect(page, width, data, args.preview, target)
            page.close()
        browser.close()
