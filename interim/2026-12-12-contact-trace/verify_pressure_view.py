"""Check the offline C-02 residual plots, counts, controls and raw CSV."""

import argparse
import csv
from pathlib import Path

from playwright.sync_api import sync_playwright
from pressure_view import HERE, data, render


def verify(page, width, shots, payload):
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.goto((HERE / "pressure-balance.html").as_uri())
    assert page.url.endswith("#plus,3751,1")
    if shots:
        page.screenshot(path=shots / f"pressure-view-{width}.png", full_page=True)
    page.locator("#prev").click()
    assert page.url.endswith("#plus,3750,1")
    page.locator("#next").click()
    assert page.url.endswith("#plus,3751,1")
    stages, traces = payload["stages"], payload["traces"]
    assert len(stages) == 4156
    for side in ("plus", "minus"):
        page.locator("#side").select_option(side)
        for stage in range(7):
            page.locator("#stage").select_option(str(stage))
            ids = [i for i, s in enumerate(stages) if s == stage]
            assert (
                page.evaluate(
                    'Array.from(document.querySelectorAll("#chart polyline"), p=>p.points.length)'
                )
                == [len(ids)] * 2
            )
            assert not page.evaluate(
                "document.documentElement.scrollWidth > innerWidth"
            )
            for mode in range(3):
                page.locator("#mode").select_option(index=mode)
                for j in range(2):
                    a = traces[f"{side}-{j + 8}"]
                    best = max(ids, key=lambda i: a[i][mode])
                    within = sum(a[i][mode] >= 1e-10 for i in ids)
                    total = sum(v[mode] >= 1e-10 for v in a)
                    row = page.locator("#totals tr").nth(j)
                    assert row.locator("td").all_text_contents()[1:3] == [
                        f"{within} / {len(ids)}",
                        f"{total} / 4156",
                    ]
                    row.locator("button").click()
                    assert page.url.endswith(f"#{side},{best + 1},{mode}")
                    cells = page.locator(f"#table tr:nth-child({mode + 1}) td")
                    assert float(cells.nth(j + 1).inner_text()) == float(
                        f"{a[best][mode]:.3e}"
                    )
                    assert (cells.nth(j + 1).get_attribute("class") == "hit") == (
                        a[best][mode] >= 1e-10
                    )
            page.locator("#chart").click(position={"x": 28, "y": 65})
            assert page.locator("#prev").is_disabled()
            page.locator("#step").press("End")
            assert page.locator("#next").is_disabled()
    page.reload()
    assert page.url.endswith("#minus,4156,2")
    with page.expect_download() as dl:
        page.locator("#save").click()
    with dl.value.path().open(encoding="utf8", newline="") as f:
        head, *records = csv.reader(f)
    assert head == [
        "side",
        "stage",
        "step",
        "replay8",
        "check9",
        "allowance9",
        "replay9",
        "check10",
        "allowance10",
    ]
    assert len(records) == 8312
    for n, row in enumerate(records):
        side, i = ("plus" if n < 4156 else "minus"), n % 4156
        assert row[:3] == [side, str(stages[i]), str(i + 1)]
        assert (
            list(map(float, row[3:])) == traces[side + "-8"][i] + traces[side + "-9"][i]
        )
    assert not errors, errors
    print(width, "84 peak checks and 8312 CSV rows", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("edge", type=Path)
    parser.add_argument("--shots", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    payload = data()
    assert (HERE / "pressure-balance.html").read_bytes() == render(payload)
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375):
            page = browser.new_page(
                offline=True, viewport={"width": width, "height": 860}
            )
            verify(page, width, args.shots, payload)
            page.close()
        browser.close()
