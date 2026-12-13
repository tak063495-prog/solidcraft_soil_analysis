"""Exercise the offline C-01 comparison and verify every exported row."""

import argparse
import csv
from pathlib import Path

from opening_matrix import PAGE, data, render
from playwright.sync_api import sync_playwright


def check_export(path, source):
    with path.open(encoding="utf8", newline="") as f:
        reader = csv.DictReader(f)
        assert len(reader.fieldnames) == 18
        count = 0
        for route in source["routes"]:
            for i, method in enumerate(route["methods"]):
                for j, field in enumerate(source["fields"]):
                    for k, stage in enumerate(source["stages"]):
                        row = next(reader)
                        count += 1
                        assert [
                            row[key] for key in ("route", "method", "field", "scope")
                        ] == [route["id"], ("control", "weighted")[i], field, stage]
                        ref = method["cells"][j][k]
                        kind = "mismatch" if field in source["categories"] else "norm"
                        assert row["kind"] == kind
                        delta = (
                            ref["mismatches"]
                            if kind == "mismatch"
                            else [ref["coarse_norm"], ref["fine_norm"]]
                        )
                        assert [
                            float(row["diff_256_512"]),
                            float(row["diff_512_1024"]),
                        ] == delta
                        assert row["pass"] == str(ref["pass"]).lower()
                        for key in ("observed_order", "cosine"):
                            assert (float(row[key]) if row[key] else None) == ref.get(
                                key
                            )
                        for n, trial in zip(
                            source["levels"], method["trials"], strict=True
                        ):
                            assert [
                                int(row[f"{key}_{n}"])
                                for key in ("attempts", "rejected")
                            ] == trial[k]
                        assert row["report"] == route["reports"][i]["name"]
                        assert row["sha256"] == route["reports"][i]["sha256"]
        assert count == 2112 and next(reader, None) is None


def inspect(page, source, width, shots):
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.set_viewport_size({"width": width, "height": 980})
    page.goto(PAGE.as_uri())

    def check():
        assert not errors, errors
        assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
        assert page.locator("#bars button").count() == 6
        assert page.locator("#bars button[aria-pressed=true]").count() == 1

    check()
    if shots:
        page.screenshot(path=shots / f"matrix-{width}.png", full_page=True)
    assert "12 点" in page.inner_text("#note")
    j = list(source["fields"]).index("reaction")
    for idx, route in enumerate(source["routes"]):
        page.locator("#bars button").nth(idx).click()
        assert route["name"] in page.inner_text("#title")
        for k, method in enumerate(route["methods"]):
            cells = (
                page.locator("#metrics tbody tr")
                .nth(k)
                .locator("td")
                .all_text_contents()
            )
            for col, key in enumerate(("coarse_norm", "fine_norm")):
                original = method["cells"][j][3][key] * 1e6
                assert abs(float(cells[col]) - original) < 5.1e-6 * original
        check()
    page.select_option("#stage", "common")
    page.select_option("#pair", "coarse")
    assert page.locator("#trials tbody tr:last-child td").first.inner_text() == str(
        sum(t[-1][0] for t in source["routes"][-1]["methods"][0]["trials"])
    )
    page.select_option("#field", "contact_status")
    assert page.locator("#metrics tbody tr").first.locator(
        "td"
    ).all_text_contents() == ["0", "0", "—", "—", "合格"]
    page.locator("summary").click()
    check()
    if width == 1280:
        for stage in source["stages"]:
            page.select_option("#stage", stage)
            for field in source["fields"]:
                page.select_option("#field", field)
                assert source["fields"][field] in page.inner_text("#title")
        with page.expect_download() as download:
            page.click("#csv")
        file = download.value
        assert file.suggested_filename == "c01-opening.csv"
        check_export(file.path(), source)
        check()
    print(width, "verified")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("--shots", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("assertions required")
    source = data()
    assert PAGE.read_bytes() == render(source)
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.browser, headless=True)
        for width in (1280, 820, 375, 320):
            page = browser.new_page(offline=True)
            inspect(page, source, width, args.shots)
            page.close()
        browser.close()
