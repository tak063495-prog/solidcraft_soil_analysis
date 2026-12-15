"""Verify all 28 history views and 39,924 downloaded rows in an offline browser."""

import argparse
import csv
from pathlib import Path

from duffy_history_report import FIRST, KEYS, METRICS, compare_history, status
from duffy_history_view import PAGE, render
from playwright.sync_api import sync_playwright


def pct(v):
    return f"{v / 1e7:.7f}%"


def check_csv(page, series):
    with page.expect_download() as output:
        page.click("#csv")
    with output.value.path().open(encoding="ascii", newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == [
            "side",
            "metric",
            "rule",
            "reference",
            "step",
            "lower_ppb",
            "upper_ppb",
            "status",
        ]
        count = 0
        for side, rules in series.items():
            for j, key in enumerate(METRICS, 1):
                for rule, rows in rules.items():
                    for row in rows:
                        lo, hi = row[j]
                        assert next(reader) == [
                            side,
                            key,
                            rule,
                            "d6",
                            str(row[0]),
                            str(lo),
                            str(hi),
                            status(lo, hi),
                        ]
                        count += 1
        assert count == 39924 and next(reader, None) is None


def inspect(page, width, report, series, preview):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on(
        "request",
        lambda r: errors.append(r.url) if not r.url.startswith("file:") else None,
    )
    page.goto(PAGE.resolve().as_uri())
    assert page.input_value("#step") == "832"
    if preview:
        page.screenshot(path=preview / f"rules-{width}.png", full_page=True)
    for side, rules in series.items():
        page.select_option("#side", side)
        for j, metric in enumerate(METRICS, 1):
            page.select_option("#metric", metric)
            for stage in ("all", "1", "2", "3", "4", "5", "6"):
                page.select_option("#stage", stage)
                assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
                assert page.locator("#graph polyline").count() == 3
                assert page.evaluate(
                    "Array.from(document.querySelectorAll('polyline')).every(p=>isFinite(p.getTotalLength())&&p.getTotalLength()>0)"
                )
                expected = []
                for key in KEYS:
                    group = report["sides"][side][key]["groups"][stage]
                    stats = group[metric]
                    base = "#c" + key
                    assert page.inner_text(base + " .total") == pct(stats["upper_ppb"])
                    assert (
                        page.inner_text(base + " strong").replace("\n", " ")
                        == f"{stats['within']:,} / {group['defined']:,} 件"
                    )
                    if key == "P8":
                        expected = [
                            i for a, b in stats["exceeds"] for i in range(a, b + 1)
                        ]
                    page.locator(base + " button").evaluate("(b)=>b.click()")
                    step = stats["largest_upper_step"]
                    assert page.input_value("#step") == str(step)
                    lo, hi = rules[key][step - FIRST][j]
                    assert page.inner_text("#v" + key + " .low") == pct(lo)
                    assert page.inner_text("#v" + key + " .high") == pct(hi)
                buttons = page.locator("#jump button")
                assert [int(i) for i in buttons.all_text_contents()] == expected
                if expected:
                    buttons.last.click()
                    assert page.input_value("#step") == str(expected[-1])
                    assert page.inner_text("#vP8 em") == "基準超過"
                page.press("#slider", "Home")
                assert page.is_disabled("#prev")
                page.press("#slider", "End")
                assert page.is_disabled("#next")
    page.select_option("#stage", "all")
    page.fill("#step", "842")
    page.press("#step", "Tab")
    assert page.inner_text("#vP8 em") == "基準以内"
    page.select_option("#metric", "field")
    assert page.inner_text("#vP8 em") == "基準超過"
    page.click("#next")
    assert page.input_value("#step") == "843"
    page.click("#prev")
    assert page.input_value("#step") == "842"
    page.click("#cd5 button")
    assert page.input_value("#step") == "1047"
    assert "副増分" in page.inner_text("#note")
    page.select_option("#stage", "1")
    page.click("#graph")
    assert 880 < int(page.input_value("#step")) < 945
    page.click("summary")
    assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    check_csv(page, series)
    assert not errors, errors
    print(width, "28 views and CSV OK", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    cli.add_argument("--preview", type=Path)
    args = cli.parse_args()
    report, series = compare_history()
    if not __debug__ or PAGE.read_bytes() != render(report, series):
        raise ValueError("changed comparison or assertions disabled")
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375, 320):
            page = browser.new_page(
                viewport={"width": width, "height": 900}, offline=True
            )
            page.set_default_timeout(5000)
            inspect(page, width, report, series, args.preview)
            page.close()
        browser.close()
