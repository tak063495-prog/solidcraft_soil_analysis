"""Verify all 18 selections, keyboard navigation, export and small screens."""

import argparse
import csv
from pathlib import Path

from face_view import HASHES, PAGE, WINDOWS, catalog, render


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def inspect(page, width, data):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on(
        "request",
        lambda req: (
            errors.append(req.url) if req.url.startswith(("http:", "https:")) else None
        ),
    )
    page.goto(PAGE.resolve().as_uri())
    page.set_default_timeout(5000)
    require(page.inner_text("#bulk") == str(data["principal"]), "bulk stress")
    page.focus('[data-window="open_1"]')
    page.keyboard.press("Enter")
    require(
        page.locator("[aria-pressed=true]").get_attribute("data-window") == "open_1",
        "keyboard",
    )
    total = 0
    for side in HASHES:
        page.select_option("#side", side)
        for k in WINDOWS:
            page.click(f'[data-window="{k}"]')
            require(
                page.locator(".track .active").get_attribute("data-span") == k,
                "highlight",
            )
            options = page.locator("#stage option")
            for i in range(options.count()):
                stage = options.nth(i).get_attribute("value")
                require(bool(options.nth(i).text_content()), "unlabelled stage")
                page.select_option("#stage", stage)
                observed = page.locator("article").evaluate_all("""cards=>cards.map(c=>[
                    c.dataset.rule,c.className,...Array.from(c.querySelectorAll("b"),e=>e.textContent)
                ])""")
                rows = [r for r in data["rows"] if r[1:4] == [side, k, stage]]
                require(len(rows) == len(observed) == 4, "four rules")
                for got, r in zip(observed, rows, strict=True):
                    rule, _, _, _, a, b, n, ok, step, peak, inside, radius = r
                    require(
                        got[:3] == [rule, "pass" if ok == n else "fail", f"{ok} / {n}"]
                        and abs(float(got[3]) - peak) <= 5.01e-6 * peak
                        and got[4:]
                        == [
                            str(step),
                            f"{((radius + 999) // 1000) / 1000:.3f} pm",
                            f"{inside} / {n}",
                        ],
                        "different visible results",
                    )
                    require(f"{a:,}〜{b:,}" in page.inner_text("#range"), "range")
                require(
                    page.evaluate("document.documentElement.scrollWidth<=innerWidth"),
                    "overflow",
                )
                total += 1
    require(total == 18 and not errors, "errors or missing selections")
    with page.expect_download() as download:
        page.click("#save")
    with download.value.path().open(encoding="utf8", newline="") as f:
        content = csv.reader(f)
        require(next(content) == data["columns"], "CSV header")
        for got, expected in zip(content, data["rows"], strict=True):
            expected = list(map(str, expected))
            require(
                len(got) == len(expected)
                and float(got[9]) == float(expected[9])
                and got[:9] + got[10:] == expected[:9] + expected[10:],
                "CSV values",
            )
    print(width, total, len(data["rows"]), flush=True)


if __name__ == "__main__":
    from playwright.sync_api import sync_playwright

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("edge", type=Path)
    args = p.parse_args()
    data = catalog()
    require(PAGE.read_bytes() == render(data), "changed HTML")
    with sync_playwright() as tool:
        browser = tool.chromium.launch(executable_path=args.edge, headless=True)
        try:
            for w in (1280, 375, 320):
                page = browser.new_page(
                    viewport={"width": w, "height": 900}, offline=True
                )
                inspect(page, w, data)
                page.close()
        finally:
            browser.close()
