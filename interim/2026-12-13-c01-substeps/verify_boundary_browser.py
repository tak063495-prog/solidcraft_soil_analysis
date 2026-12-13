"""Check field selection, every decision marker and phone layout offline."""

import argparse
import csv
from pathlib import Path

from boundary_report import PAGE, payload, render
from playwright.sync_api import sync_playwright


def verify(page, data, width, screenshot=None):
    failures = []
    page.on("pageerror", lambda e: failures.append(str(e)))
    page.set_viewport_size({"width": width, "height": 960})
    page.goto(PAGE.as_uri())
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    assert page.locator("#matrix button").count() == 22 * 8
    assert page.locator("#selection").inner_text() == "再接触の反力"
    assert page.evaluate("""() => {
        const b=document.querySelector('#matrix button[aria-pressed=true]');
        return b.getBoundingClientRect().right<=document.querySelector('.scroll').getBoundingClientRect().right
          && b.getBoundingClientRect().left>=b.closest('tr').cells[0].getBoundingClientRect().right
    }""")
    versions = data["versions"]
    count = len(versions)
    assert page.locator("#cards .miss").count() == sum(
        not v["cells"][16][3]["pass"] for v in versions
    )
    assert page.locator("#options button").count() == count
    assert page.locator("#sources code").all_text_contents() == [
        v["sha256"] for v in versions
    ]

    def check_attempts(index, stage):
        assert data["stages"][stage] in page.locator("#costName").inner_text()
        assert page.locator("#trials .active th").inner_text() == chr(65 + index)
        assert page.locator("#trials td").all_text_contents() == [
            f"{levels[stage][0]} ({levels[stage][1]})"
            for v in versions
            for levels in v["trials"]
        ]
        assert page.locator("#cost").evaluate("e=>e.scrollWidth<=e.clientWidth")

    check_attempts(count - 1, 3)
    assert page.locator("#phases").is_visible()
    assert page.locator("#phaseRows th").all_text_contents() == [
        "C",
        "D",
        "G",
        "H",
        "I",
    ]
    assert page.locator("#phaseRows td").all_text_contents() == [
        f"{v:+.3e}".replace("e-0", "e-") if abs(v) < 0.001 else f"{v:+.4f}"
        for _, *values in data["phases"]
        for v in values
    ]
    if screenshot:
        page.screenshot(path=screenshot / f"comparison-{width}.png", full_page=True)
    for field in range(10, 14):
        page.locator("#matrix tr").nth(field).locator("button").nth(2).click()
        assert page.locator("#balance").is_visible()
        assert not page.locator("#phases").is_visible()
        assert data["fields"][field] in page.locator("#balanceTitle").inner_text()
        rows = data["work"][str(field)]
        assert page.locator("#split th").all_text_contents() == [
            chr(65 + i) + (" 256→512" if level == "coarse" else " 512→1024")
            for i, level, *_ in rows
        ]
        assert page.locator("#split td").all_text_contents() == [
            ("—" if x is None else f"{(x * 1e6 if j < 3 else x):.4f}")
            for _, _, *values in rows
            for j, x in enumerate(values)
        ]
        assert page.locator("#balance .scroll").evaluate(
            "el=>el.clientWidth<=el.parentElement.clientWidth"
        )
    page.locator("#matrix tr").nth(13).locator("button").nth(1).click()
    assert not page.locator("#balance").is_visible()
    for i, v in enumerate(data["versions"]):
        page.locator("#options button").nth(i).click()
        assert page.locator("#options button[aria-pressed=true]").count() == 1
        assert (
            page.locator("#matrix .miss").count()
            == 154 - v["passed"] + 22 - v["common"]
        )
        assert page.locator("#next").is_disabled() == (v["passed"] == 154)
        page.locator("#matrix tr").nth(13).locator("button").nth(2).click()
        assert page.locator("#split .active").count() == (2 if i in (4, 5) else 0)
        for stage in range(8):
            page.locator("#matrix tr").nth(16).locator("button").nth(stage).click()
            check_attempts(i, stage)
        expected = [
            data["stages"][col] + "の" + data["fields"][row]
            for row, line in enumerate(v["cells"])
            for col, m in enumerate(line[:-1])
            if not m["pass"]
        ]
        seen = set()
        for _ in expected:
            page.locator("#next").click()
            assert page.locator("#matrix button.miss[aria-pressed=true]").count() == 1
            seen.add(page.locator("#selection").inner_text())
        assert seen == set(expected)
    page.locator("#matrix tr").nth(20).locator("button").last.click()
    assert page.locator("#selection").inner_text() == "全工程の接触状態"
    assert page.locator("#cards dd").all_text_contents() == ["0"] * (2 * count)
    page.locator("#matrix tr").nth(3).locator("button").first.click()
    assert page.locator("#cards .miss").count() == sum(
        not v["cells"][3][0]["pass"] for v in versions
    )
    assert page.locator("#cards dd").count() == 4 * count
    with page.expect_download() as download:
        page.locator("#csv").click()
    item = download.value
    assert item.suggested_filename == "c01-opening-80.csv"
    with item.path().open(encoding="utf-8-sig", newline="") as stream:
        header, *rows = csv.reader(stream)
    assert len(header) == 14 and len(rows) == count * 22 * 8
    assert all(len(row) == len(header) for row in rows)
    for k, version in enumerate(data["versions"]):
        for i, field in enumerate(version["cells"]):
            for j, cell in enumerate(field):
                row = rows[k * 176 + i * 8 + j]
                assert row[0].startswith(chr(65 + k)) and row[:2] == [
                    version["title"],
                    version["note"],
                ]
                assert row[2:5] == [
                    data["fields"][i],
                    data["stages"][j],
                    "1792" if j == 7 else "256",
                ]
                assert (row[5] != "未達") == cell["pass"]
                assert row[12:] == [version["source"], version["sha256"]]
                if "mismatches" in cell:
                    assert row[6:10] == [""] * 4
                    assert list(map(int, row[10:12])) == cell["mismatches"]
                else:
                    assert row[10:12] == [""] * 2
                    for index, key in enumerate(
                        ["coarse_norm", "fine_norm", "observed_order", "cosine"], 6
                    ):
                        assert (float(row[index]) if row[index] else None) == cell[key]
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    assert not failures, failures
    print(
        "Verified", count, "conditions, attempts, CSV and failure navigation at", width
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("--screenshots", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("assertions required")
    data = payload()
    assert render(data) == PAGE.read_bytes()
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=args.browser, headless=True)
        for width in (1280, 820, 375):
            tab = browser.new_page(offline=True)
            verify(tab, data, width, args.screenshots)
            tab.close()
        browser.close()
