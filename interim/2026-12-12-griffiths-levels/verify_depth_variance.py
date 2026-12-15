"""Offline browser checks of all local RMS values, exported geometry and navigation."""

import argparse
import csv
import io
from pathlib import Path

from depth_variance_view import VIEW, catalog, render


def check(edge):
    from playwright.sync_api import sync_playwright

    assert VIEW.read_bytes().replace(b"\r\n", b"\n") == render()
    data = catalog()
    problems = []
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=edge, headless=True)
        page = browser.new_page(offline=True)
        page.on("pageerror", lambda exc: problems.append(str(exc)))
        page.set_default_timeout(6000)
        for width in (1280, 375, 320):
            page.set_viewport_size({"width": width, "height": 875})
            page.goto(VIEW.as_uri() + "#159/sign/all")
            page.reload()
            assert page.locator("#cells polygon").count() == 1600
            assert page.locator('#cells polygon[fill="#ca5819"]').count() == 50
            page.click("#increase")
            assert page.input_value("#id") == "1211"
            assert "2.502129" in page.inner_text("#marker")
            page.check("#local")
            page.reload()
            assert page.is_checked("#local") and page.input_value("#id") == "1211"
            assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
            page.click("#next")
            following = next(
                i for i, r in enumerate(data["rows"], 1) if i > 1211 and r[9] > r[7]
            )
            assert int(page.input_value("#id")) == following
            for mode in ("one", "full", "reflected"):
                page.select_option("#mode", mode)
                page.click("#peak")
                assert page.input_value("#id") == "159"
                assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
            page.uncheck("#local")
            page.locator("#cells polygon").nth(1210).dispatch_event("click")
            assert page.input_value("#id") == "1211"
            with page.expect_download() as item:
                page.click("#csv")
            rows = list(
                csv.reader(io.StringIO(item.value.path().read_text(encoding="utf8")))
            )
            assert len(rows) == 1601
            total = 0
            for i, (r, v) in enumerate(zip(rows[1:], data["rows"], strict=True), 1):
                assert int(r[0]) == i
                assert [float(x) for x in r[1:7]] == [x / 80 for x in v[:6]]
                assert float(r[7]) == v[6] / 12800
                assert list(map(int, r[8:])) == [*v[7:], v[9] - v[7]]
                total += float(r[7])
            assert abs(total - 220) < 1e-9
            print(width, "1600 prism rows and bookmarks OK", flush=True)
        browser.close()
    assert not problems, problems


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    args = cli.parse_args()
    if not __debug__:
        cli.error("assertions required")
    check(args.edge.resolve())
