"""Check range selection, direct links and downloaded GMRES totals in Edge."""

import argparse
import csv
import json
from pathlib import Path

from paths import EVIDENCE, html
from playwright.sync_api import sync_playwright


def check(page, folder):
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    path = folder / "index.html"
    page.goto(path.as_uri())
    data = json.loads(page.locator("#data").text_content())
    assert html(data) == path.read_bytes()
    shared = data["shared"]
    retain = data["paths"][0]["label"] == "retain"
    restart = data["paths"][0]["label"] == "retain300"
    recheck = data["paths"][0]["label"] == "recheck500"
    assert page.locator("#marked").is_visible() == (retain or restart or recheck)
    if recheck:
        assert "再始動 500" in page.locator("#positions").inner_text()
        assert "再始動 300" in page.locator("#positions").inner_text()
        assert "再評価した補正を使用" in page.locator("#costs").inner_text()
        page.locator("#changes").check()
        counts = []
        for index in range(page.locator("#interval option").count()):
            page.locator("#interval").select_option(str(index))
            count = page.locator("#plot [data-change=step]").count()
            if count:
                assert page.locator("#values").text_content().count("●") == count
                counts.append(count)
                break
        assert counts
        page.reload()
        assert page.locator("#plot [data-change=step]").count() == counts[0]
        page.locator("#changes").uncheck()
    if restart:
        assert "再始動 300" in page.locator("#positions").inner_text()
        assert "再始動 180" in page.locator("#positions").inner_text()
        assert "保持なし" not in page.locator("body").inner_text()
    if retain:
        assert page.locator("#plot [data-change=retain]").count() == 4
        page.locator("#changes").check()
        marked = {
            (r["from"], r["to"])
            for path in data["paths"]
            for r in path["rows"]
            if r.get("changes")
        }
        assert page.locator("#interval option").count() == len(marked)
        page.locator("#retries").check()
        # Include a rejection on either path, even with the other trial open.
        rejected = {
            (r["from"], r["to"])
            for path in data["paths"]
            for r in path["rows"]
            if r["tag"] not in {"open", "ok"}
        }
        assert page.locator("#interval option").count() == len(marked & rejected)
        page.locator("#interval").select_option("0")
        assert page.locator("#plot [data-change=retain]").count() == 18
        assert page.locator("#values").text_content().count("▲") == 18
        assert "記録なし" in page.locator("#detail").inner_text()
        page.reload()
        assert page.locator("#changes").is_checked()
        assert page.locator("#plot [data-change=retain]").count() == 18
        page.locator("#changes").uncheck()
        page.locator("#retries").uncheck()
    assert page.locator("#point option").count() == len(shared)
    assert page.locator("#start option").count() == len(shared)
    assert not page.evaluate("document.documentElement.scrollWidth > innerWidth")

    def assert_costs(begin, end):
        expect = []
        for side in ("left", "right"):
            first = shared[begin - 1][side]["total"] if begin else 0
            expect.append(f"{shared[end][side]['total'] - first:,}")
        assert page.locator("#costs .amount").all_text_contents() == expect
        assert page.locator("#point").input_value() == str(end)
        assert page.locator("#start").input_value() == str(begin)
        assert page.locator("#start option:disabled").count() == len(shared) - end - 1

    assert_costs(0, len(shared) - 1)
    start, end = {"r180-paths": (80, 127), "retain-70": (24, 46)}.get(
        folder.name, (5, 12)
    )
    page.locator("#point").select_option(str(end))
    page.locator("#start").select_option(str(start))
    assert_costs(start, end)
    assert page.url.endswith(f",{shared[end]['load']},{shared[start - 1]['load']},0,0")
    page.reload()
    assert_costs(start, end)
    intervals = [
        {(r["from"], r["to"]): r["tag"] for r in p["rows"]} for p in data["paths"]
    ]
    common = set(intervals[0]).intersection(intervals[1])
    retries = {k for m in intervals for k, v in m.items() if v not in {"ok", "open"}}
    page.locator("#both").check()
    assert page.locator("#interval option").count() == len(common)
    page.locator("#retries").check()
    assert page.locator("#interval option").count() == len(common & retries)
    assert page.url.endswith(",1,1")
    page.reload()
    assert page.locator("#interval option").count() == len(common & retries)
    assert_costs(start, end)
    page.locator("#both").uncheck()
    assert page.locator("#interval option").count() == len(retries)
    page.locator("#retries").uncheck()
    assert page.locator("#interval option").count() == len(
        set(intervals[0]).union(intervals[1])
    )
    page.locator("#point").select_option("0")
    assert_costs(0, 0)
    page.locator("#interval").select_option("0")
    assert page.locator("#prev").is_disabled()
    assert page.locator("#plot circle").count() > 0
    page.locator("#next").click()
    assert page.locator("#interval").input_value() == "1"
    if folder.name == "recheck-46875":
        page.goto(path.as_uri() + "#0.4375,0.46875,0.46875,0.4375,1,1,1")
        page.reload()
        assert page.locator("#plot [data-change=step]").count() == 2
        assert (
            "3,510" in page.locator("#detail").inner_text()
            or "3510" in page.locator("#detail").inner_text()
        )
        assert_costs(14, 15)
    page.locator("summary").click()
    assert page.locator("#values tbody tr").count() > 0
    assert not page.evaluate("document.documentElement.scrollWidth > innerWidth")
    with page.expect_download() as pending:
        page.locator("#download").click()
    with pending.value.path().open(newline="", encoding="utf8") as src:
        rows = list(csv.DictReader(src))
    secant = data["paths"][0]["label"] == "secant"
    names = ("secant_180", "standard_60") if secant else ("aitken", "h9")
    if retain:
        names = ("retain_180", "secant_180")
        assert pending.value.suggested_filename == "retain-gmres.csv"
    if restart:
        names = ("retain_300", "retain_180")
        assert pending.value.suggested_filename == "restart-gmres.csv"
    if recheck:
        names = ("recheck_500", "retain_300")
        assert pending.value.suggested_filename == "recheck-gmres.csv"
    for row, point in zip(rows, shared, strict=True):
        assert float(row.pop("load_fraction")) == point["load"]
        for side, label in zip(("left", "right"), names, strict=True):
            for key, value in point[side].items():
                assert int(row.pop(f"{label}_{key}")) == value
        assert not row
    assert not errors, errors
    print(folder.name, page.viewport_size["width"], len(rows), "loads checked")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("edge", type=Path)
    args = parser.parse_args()
    with sync_playwright() as driver:
        browser = driver.chromium.launch(executable_path=args.edge, headless=True)
        for folder in (
            EVIDENCE,
            EVIDENCE.with_name("r180-paths"),
            EVIDENCE.with_name("retain-paths"),
            EVIDENCE.with_name("retain-70"),
            EVIDENCE.with_name("retain-96875"),
            EVIDENCE.with_name("restart-43"),
            EVIDENCE.with_name("recheck-43"),
            EVIDENCE.with_name("recheck-46875"),
            EVIDENCE.with_name("recheck-passage"),
        ):
            for width in 1280, 375:
                page = browser.new_page(
                    viewport={"width": width, "height": 860}, offline=True
                )
                check(page, folder)
                page.close()
        browser.close()


if __name__ == "__main__":
    main()
