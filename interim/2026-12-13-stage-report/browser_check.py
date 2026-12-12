"""Exercise all report tabs and numerical controls with network access disabled."""

import argparse
import json
from pathlib import Path

from playwright.sync_api import expect, sync_playwright


def panel(page, index):
    page.locator("nav button").nth(index).click()
    page.wait_for_function(
        "index=>document.querySelectorAll('nav button')[index].getAttribute('aria-pressed')==='true'",
        arg=index,
    )


def download(page, button):
    with page.expect_download() as event:
        button.click()
    return event.value.path().read_bytes()


def inspect(page, path, out):
    page.goto(path.as_uri())
    data = json.loads(
        path.read_text(encoding="utf-8")
        .split('<script id="report" type="application/json">')[1]
        .split("</script>")[0]
    )
    n = len(data["frames"])
    assert page.locator("nav button").count() == 1 + len(data["pages"])
    assert page.locator("#stages tbody tr").count() == n
    columns = page.locator("#quantity option").count()
    assert columns == (7 if "sliding_percent" in data["frames"][0] else 4)
    for width in (1280, 375):
        page.set_viewport_size({"width": width, "height": 880})
        assert page.evaluate(
            "document.documentElement.scrollWidth<=innerWidth && document.getElementById('reader').scrollWidth<=innerWidth"
        )
        page.locator("#reader").evaluate("e=>e.scrollTop=0")
        if out:
            page.screenshot(path=str(out / f"{path.stem}-{width}.png"))
        for i in range(columns):
            page.locator("#quantity").select_option(str(i))
            assert page.locator("#chart circle").count() == n
            page.locator("#chart circle").last.click()
            assert int(page.locator("#step").input_value()) == n - 1
            assert page.locator("#next").is_disabled()
            page.locator("#prev").click()
            assert int(page.locator("#step").input_value()) == n - 2
        for i in range(n):
            page.locator("#stages button").nth(i).click()
            assert int(page.locator("#step").input_value()) == i
            assert page.locator("#stages tr[aria-current=true] button").count() == 1
            if data["bodies"]:
                assert page.locator("#bodyTable tr[aria-current=true]").count() > 0
        page.locator("#step").select_option("0")
        assert page.locator("#prev").is_disabled()
        page.locator("#next").click()
        for i, item in enumerate(data["pages"], 1):
            panel(page, i)
            frame = page.locator("iframe:visible").content_frame
            frame.locator("body").wait_for()
            assert len(frame.locator("body").inner_text()) > 50
            name = item["label"]
            if name != "試行履歴":
                expect(frame.locator("select#stage,select#frame")).to_have_js_property(
                    "selectedIndex", 1
                )
            if name == "断面図":
                assert frame.locator("#stage option").count() == n
                frame.locator("#stage").select_option(index=n - 1)
            elif name == "接触面":
                assert frame.locator("#frame option").count() == n
                frame.locator("#frame").select_option(index=0)
            elif name == "試行履歴":
                assert frame.locator("#phase option").count() >= 1
            elif name.startswith("測線"):
                frame.locator("#frame").select_option(index=0)
                if width == 1280:
                    assert (
                        len(download(page, frame.locator("#download")).splitlines()) > n
                    )
            else:
                assert frame.locator("#stage option").count() == n
                if width == 1280:
                    btn = "#csv" if name == "修正 Cam Clay" else "#save"
                    assert len(download(page, frame.locator(btn)).splitlines()) > n
            if width == 375 and out and i == 1:
                page.screenshot(path=str(out / f"{path.stem}-inner.png"))
        panel(page, 1)
        assert (
            page.locator("iframe:visible")
            .content_frame.locator("#stage")
            .evaluate("e=>e.selectedIndex")
            == n - 1
        )
        panel(page, 0)
        assert page.locator("#step").input_value() == "1"
    for i, value in enumerate(data["csv"].values()):
        assert (
            download(page, page.locator("#downloads button").nth(i)) == value.encode()
        )
    print(path.name, n, len(data["pages"]) + 1, columns, "checked", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--browser", required=True, type=Path)
    parser.add_argument("--screens", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("enable assertions")
    jobs = sorted(args.directory.resolve().glob("*.html"))
    assert jobs
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.browser, headless=True)
        ctx = browser.new_context(offline=True)
        errors = []
        for path in jobs:
            page = ctx.new_page()
            page.set_default_timeout(8000)
            page.on("pageerror", lambda e: errors.append(str(e)))
            page.on(
                "request",
                lambda req: (
                    errors.append(req.url)
                    if req.url.startswith(("https:", "http:"))
                    else None
                ),
            )
            inspect(page, path, args.screens)
            page.close()
            assert not errors, errors
        browser.close()
