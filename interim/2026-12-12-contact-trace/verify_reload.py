"""Check each remaining threshold crossing and every reload CSV row offline."""

import argparse
import csv
from pathlib import Path

from energy_report import PAGE, compare, options, render, targets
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
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
        if missing:
            assert int(page.input_value("#step")) == gains[0]
            jumps = [missing[0], missing[-1] + 1, 3393]
            tests = [missing[0] - 1, missing[0], missing[-1], missing[-1] + 1]
        else:
            peak, _, bound = max(rows, key=lambda r: r[2])
            jumps = [peak]
            tests = [gains[0] - 1, gains[0], gains[-1], gains[-1] + 1]
            assert len(rows) == 572
            assert page.input_value("#scope") == "all"
            assert int(page.input_value("#step")) == peak
            assert "上限が最大" in page.inner_text("#jump")
            assert "保留はありません" in page.inner_text("#pending")
            assert f"{bound / 1e7:.7f}%" in page.inner_text("#pending")
            page.press("#slider", "Home")
            assert page.input_value("#step") == "3073"
            page.press("#slider", "End")
            assert page.input_value("#step") == "3644"
            page.click("#gain")
            assert page.input_value("#scope") == "zoom"
            assert int(page.input_value("#step")) == gains[0]
            assert "新たに" in page.inner_text("#status")
        for k in jumps:
            page.click("#jump")
            assert int(page.input_value("#step")) == k
            assert (page.inner_text("#status") == "保留") == (k in missing)
        if not missing:
            page.select_option("#scope", "zoom")
            assert "0.07%" in page.inner_text("#note")
        page.press("#slider", "Home")
        assert page.is_disabled("#prev")
        assert page.input_value("#step") == "3393"
        page.locator("#plot").click()
        assert abs(int(page.input_value("#step")) - 3439) <= 6
        page.press("#slider", "End")
        assert page.is_disabled("#next")
        for i in tests:
            page.fill("#step", str(i))
            page.press("#step", "Tab")
            n, a, b = rows[i - rows[0][0]]
            assert (page.inner_text("#status") == "保留") == (i in missing)
            assert ("新たに" in page.inner_text("#status")) == (i in gains)
            assert (
                n == i
                and page.inner_text("#diff") == f"{a / 1e7:.7f}% → {b / 1e7:.7f}%"
            )
        if not missing:
            page.select_option("#scope", "all")
            assert int(page.input_value("#step")) == peak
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
    print(
        width,
        "both sides, boundaries, selection and",
        sum(map(len, series.values())),
        "CSV rows OK",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    cli.add_argument("--preview", type=Path)
    options(cli)
    args = cli.parse_args()
    report, data = compare(args.refine, args.quarter)
    _, target = targets(args.refine, args.quarter)
    if (
        not __debug__
        or render(report, data, args.refine, args.quarter) != target.read_bytes()
    ):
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
