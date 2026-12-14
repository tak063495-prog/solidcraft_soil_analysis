"""Exercise selection, signed quantities and all exported C-01 points in offline Edge."""

import argparse
import csv
from pathlib import Path

from playwright.sync_api import sync_playwright
from point_view import PAGE, build, series

KEYS = ("total", "carried", "mixed", "added", "negative")


def check_csv(page, rows):
    with page.expect_download() as event:
        page.click("#csv")
    with event.value.path().open(encoding="utf-8-sig", newline="") as stream:
        data = list(csv.reader(stream))
    assert len(data) == len(rows) * 96 + 1
    j = 1
    for case in rows:
        for stage, r in case["stages"].items():
            for i in range(32):
                line = data[j]
                assert list(map(int, line[:3])) == case["floors"]
                assert line[3:5] == [stage, str(i + 1)]
                assert float(line[5]) == r["cosine"]
                assert line[6] == str(r["meets"]).lower()
                assert list(map(float, line[7:])) == [r[k][i] for k in KEYS]
                j += 1


def inspect(page, path, rows, width, preview=None):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on(
        "request",
        lambda r: errors.append(r.url) if not r.url.startswith("file:") else None,
    )
    page.goto(path.as_uri())
    if preview is not None:
        page.screenshot(path=preview / ("c01-" + str(width) + ".png"), full_page=True)
    assert page.is_disabled("#prev")
    for stage in ("reverse", "reload", "return"):
        page.select_option("#stage", stage)
        for key in KEYS:
            page.select_option("#metric", key)
            buttons = page.locator(".grid button")
            assert buttons.count() == 32 * len(rows)
            actual = page.locator(".grid b").all_text_contents()
            expect = [
                str(v) if key == "negative" else "−" if v < 0 else "+" if v > 0 else "0"
                for c in rows
                for v in c["stages"][stage][key]
            ]
            assert actual == expect
            assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
            assert page.locator(".grid button").evaluate_all(
                "a=>a.every(b=>b.scrollWidth<=b.clientWidth+1)"
            )
        page.locator(".grid button b").last.click()
        assert page.is_disabled("#next")
        assert page.locator(".grid button[aria-pressed=true]").count() == len(rows)
        page.click("#prev")
        assert page.inner_text("#selected").endswith("31")
        details = page.locator("#detail dd").all_text_contents()
        for i, c in enumerate(rows):
            r = c["stages"][stage]
            assert details[5 * i + 4] == str(r["negative"][30]) + " / 256"
            for index, key in enumerate(KEYS[:-1]):
                assert abs(float(details[5 * i + index]) - r[key][30]) < 0.0005001
        page.click("#next")
    page.click("summary")
    check_csv(page, rows)
    assert not errors, errors
    print(
        width, len(rows) * 96, "rows, 3 stages, 5 metrics, offline CSV OK", flush=True
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("--html", type=Path, default=PAGE)
    cli.add_argument("--mid", action="store_true")
    cli.add_argument("--preview", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    path = args.html.resolve(strict=True)
    assert path.read_bytes() == build(args.mid)
    rows = series(args.mid)
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.browser, headless=True)
        for w in (1280, 375, 320):
            page = browser.new_page(offline=True, viewport={"width": w, "height": 900})
            inspect(page, path, rows, w, args.preview)
            page.close()
        browser.close()
