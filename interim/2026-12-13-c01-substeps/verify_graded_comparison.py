"""Check the eight comparisons, stage breakdowns and CSV on offline pages."""

import argparse
import csv
import math
from pathlib import Path

from graded_comparison import PAGE, STAGES, evaluate, render
from playwright.sync_api import sync_playwright


def check_csv(path, cases):
    with path.open(encoding="utf8", newline="") as source:
        rows = list(csv.DictReader(source))
    seen = set()
    for row in rows:
        key, name, scope, pair = (row[k] for k in ("case", "field", "scope", "pair"))
        seen.add((key, name, scope, pair))
        record = cases[key]
        group = record["comparisons"][name][scope]
        item = group[pair]
        assert float(row["norm"]) == item["norm"]
        assert float(row["cosine"]) == group["cosine"]
        assert float(row["change"]) == item["change"]
        assert row["smaller"] == str(item["smaller"]).lower()
        assert row["candidate"] == str(record["candidate"]).lower()
        for stage in STAGES:
            cost = row["squared_" + stage]
            if scope == "common":
                assert float(cost) == item["squared_contributions"][stage]
            else:
                assert cost == ""
    assert len(seen) == len(rows) == 40


def inspect(page, cases, width, capture):
    errors = []
    page.on("pageerror", lambda err: errors.append(str(err)))
    page.goto(PAGE.as_uri())
    assert page.locator("#case").input_value() == "partial_graded"
    if capture:
        page.screenshot(path=capture / f"graded-{width}.png", full_page=True)
    for key, case in cases.items():
        if key == "baseline":
            continue
        page.select_option("#case", key)
        assert page.inner_text("#verdict").startswith(str(case["smaller"]) + " / 8")
        assert ("改善候補" in page.inner_text("#verdict")) == case["candidate"]
        states = page.evaluate("""() => Array.from(document.querySelectorAll("#choices button"),button=>{
            button.click();
            const text=id=>document.getElementById(id).textContent;
            return [
              button.getAttribute("aria-pressed"),text("title"),text("value"),
              text("total"),button.lastChild.textContent,
              document.querySelectorAll("#graph .row").length,
              document.documentElement.scrollWidth>innerWidth
            ];
        })""")
        assert len(states) == 8
        for i, (active, title, value, total, change, length, overflow) in enumerate(
            states
        ):
            assert active == "true" and length == 7 and not overflow, (width, key, i)
            field = ("plastic_dissipation", "reaction")[i // 4]
            scope = ("common", "recontact")[i // 2 % 2]
            pair = ("coarse", "fine")[i % 2]
            assert title.startswith(("全工程", "再接触")[i // 2 % 2])
            assert ("累積塑性散逸" if i < 4 else "反力") in title
            metric = case["comparisons"][field]
            item = metric[scope][pair]
            assert f"{item['norm'] * 1e6:.3f}" in value
            parts = metric["common"][pair]["squared_contributions"]
            for label, number in [
                (change, item["change"]),
                (total, math.fsum(parts.values())),
            ]:
                assert (
                    abs(float(label[:-1].replace("−", "-")) - number * 100) <= 0.005001
                )
    with page.expect_download() as pending:
        page.click("#csv")
    check_csv(pending.value.path(), cases)
    page.click('a[href="partial-factors.html"]')
    page.wait_for_selector("#field")
    assert not errors, errors
    print(width, "32 comparisons, 40 CSV records and navigation verified")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    cli.add_argument("--capture", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    summary = evaluate()
    assert render(summary) == PAGE.read_bytes()
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375, 320):
            page = browser.new_page(
                viewport={"width": width, "height": 920}, offline=True
            )
            inspect(page, summary["cases"], width, args.capture)
            page.close()
        browser.close()
