"""Offline regression of the C-02 partial opening figure, deep links and CSV."""

import argparse
import csv
import json
from pathlib import Path

from normal_review import HERE, render
from playwright.sync_api import sync_playwright


def verify(page, width, shots):
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    file = HERE / "normal-review.html"
    page.goto(file.as_uri())
    rows = json.loads(page.locator("#data").text_content())
    assert file.read_bytes() == render(rows)
    assert len(rows) == 364 and page.url.endswith("#plus,3715,42560")
    if shots:
        page.screenshot(path=shots / f"normal-review-{width}.png", full_page=True)
    page.locator("#side").select_option("minus")
    assert page.url.endswith("#minus,3715,42560")
    page.locator("#back").click()
    assert page.url.endswith("#minus,3714,42560")
    page.locator("#next").click()
    assert page.url.endswith("#minus,3715,42560")
    for side in ("plus", "minus"):
        page.locator("#side").select_option(side)
        for stage in ("open", "recontact", "reload", "return"):
            group = [r for r in rows if r[:2] == [side, stage]]
            page.locator("#phase").select_option(stage)
            assert page.locator("#chart circle").count() == len(group)
            assert not page.evaluate(
                "document.documentElement.scrollWidth > innerWidth"
            )
            for j, points in enumerate((2660, 10640, 42560), 3):
                page.locator(f'[data-col="{j}"]').click()
                page.locator("#peak").click()
                best = max(group, key=lambda r: r[j])
                assert page.url.endswith(f"#{side},{best[2]},{points}")
                assert page.locator("#move").inner_text() == f"{best[6]:.3f}"
                assert page.locator("#error").inner_text() == f"{best[7]:.3f}"
                assert page.locator("#flag").get_attribute("class") == (
                    "over" if best[j] > 10 else ""
                )
            page.locator("#chart").click(position={"x": 38, "y": 100})
            assert page.locator("#back").is_disabled()
            page.locator("#slider").press("End")
            assert page.locator("#next").is_disabled()
    page.locator('[data-col="4"]').click()
    link = page.url
    page.reload()
    assert page.url == link and link.endswith("#minus,3796,10640")
    with page.expect_download() as dl:
        page.locator("#csv").click()
    with dl.value.path().open(encoding="utf8", newline="") as f:
        head, *records = csv.reader(f)
    assert len(head) == 9 and len(records) == len(rows)
    for row, record in zip(rows, records, strict=True):
        assert row[:2] == record[:2] and row[2:] == list(map(float, record[2:]))
    assert not errors, errors
    print(width, "24 peak checks and 364 CSV rows", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("edge", type=Path)
    parser.add_argument("--shots", type=Path)
    args = parser.parse_args()
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375):
            page = browser.new_page(
                offline=True, viewport={"width": width, "height": 860}
            )
            verify(page, width, args.shots)
            page.close()
        browser.close()
