"""Check the offline rule selector, visible values, sort order and all CSV numbers."""

import argparse
import csv
from pathlib import Path

from playwright.sync_api import sync_playwright
from rule_matrix import PATH, RULES, load
from rule_view import PAGE, render


def verify(page, width, shots, data):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.set_viewport_size({"width": width, "height": 925})
    page.goto(PAGE.as_uri())
    page.wait_for_selector("#rows .line")
    if shots:
        page.screenshot(path=shots / f"rules-{width}.png")
    page.locator("summary").click()
    assert page.locator("#pairs tr").count() == 6
    all_rows = data["levels"]
    tests = 0
    for k in range(-1, 12) if width == 1280 else (-1, 0, 11):
        page.select_option("#ref", str(k))
        for rule in ("all", *RULES):
            page.select_option("#rule", rule)
            rows = [r for r in all_rows if rule == "all" or r["rule"] == rule]

            def numbers(item, k=k):
                return item["max"] if k == -1 else item["values"][k]

            for sort in ("order", "points", "slip", "integral"):
                page.select_option("#sort", sort)
                drawn = page.evaluate("""() => Array.from(document.querySelectorAll("#rows .line"),r=>
                [r.querySelector("b").textContent,r.querySelector(".points").textContent,
                ...Array.from(r.querySelectorAll(".val span"),n=>n.textContent),r.lastElementChild.textContent])""")
                ordered = rows
                if sort == "points":
                    ordered = sorted(rows, key=lambda r: r["points"])
                if sort in ("slip", "integral"):
                    ordered = sorted(
                        rows, key=lambda r: numbers(r)[int(sort == "integral")]
                    )
                for entry, r in zip(drawn, ordered, strict=True):
                    a, b = numbers(r)
                    assert entry == [
                        f"Q{r['order']}",
                        f"{r['points']:,}",
                        f"{a:.6%}",
                        f"{b:.6%}",
                        "以内" if max(a, b) <= data["threshold"] else "超過",
                    ], (width, entry)
                assert not page.evaluate(
                    "document.documentElement.scrollWidth>innerWidth"
                )
                tests += 1
    with page.expect_download() as event:
        page.click("#save")
    file = event.value
    assert file.suggested_filename == "C02_rules.csv"
    with file.path().open(encoding="ascii", newline="") as f:
        saved = list(csv.reader(f))[1:]
    assert len(saved) == 252
    for i, row in enumerate(saved):
        major, minor = divmod(i, 12)
        r = all_rows[major]
        pair = r["values"][minor]
        assert row[:5] == [
            str(r["order"]),
            r["rule"],
            str(r["points"]),
            str(r["partitions"]),
            data["references"][minor],
        ]
        assert list(map(float, row[5:8])) == [*pair, data["threshold"]]
        assert row[8] == str(max(pair) <= data["threshold"]).lower()
    assert not errors, errors
    print(width, tests, "selections", len(saved), "rows", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("--shots", type=Path)
    options = cli.parse_args()
    if not __debug__ or PAGE.read_bytes() != render():
        raise ValueError("need current HTML and assertions")
    data = load(PATH)
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=options.browser, headless=True)
        for width in (1280, 820, 375, 320):
            page = browser.new_page(offline=True)
            verify(page, width, options.shots, data)
            page.close()
        browser.close()
