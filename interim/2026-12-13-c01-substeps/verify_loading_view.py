"""Test offline C-01 comparisons and every exported cell in a Chromium browser."""

import argparse
import csv
import math
from pathlib import Path

from loading_view import OUT, PAGE, catalog, read, render, require

COLUMNS = [
    "case",
    "field",
    "scope",
    "coarse_norm",
    "fine_norm",
    "cosine",
    "coarse_mismatches",
    "fine_mismatches",
    "passed",
]


def check_csv(path, data):
    with path.open(encoding="utf8", newline="") as handle:
        first, *records = csv.reader(handle)
    require(first == COLUMNS, "CSV columns")
    expected = {}
    for name, case in data["cases"].items():
        for key, field in case.get("metrics", {}).items():
            for stage, cell in field.items():
                expected[name, key, stage] = (
                    cell.get("coarse_norm"),
                    cell.get("fine_norm"),
                    cell.get("cosine"),
                    *cell.get("mismatches", [None, None]),
                    cell["meets"],
                )
    for row in records:
        require(len(row) == len(COLUMNS), "CSV row width")
        ident = tuple(row[:3])
        require(ident in expected, "unknown or repeated CSV record")
        values = expected.pop(ident)
        require(row[-1] == str(values[-1]).lower(), "CSV verdict")
        require(
            tuple(float(x) if x else None for x in row[3:-1]) == values[:-1],
            "CSV values",
        )
    require(not expected, "missing CSV record")
    return len(records)


def check_detail(page, data, case, field, stage):
    chosen = page.locator("#buttons [aria-pressed=true]")
    require(
        page.input_value("#field") == field
        and chosen.get_attribute("data-stage") == stage,
        "wrong selection",
    )
    originals = data["cases"]["baseline"]
    cell = case["metrics"][field][stage]
    values = page.locator("#equation strong").all_text_contents()
    require(len(values) == 4, "detail comparison")
    for i, src in enumerate((originals, case)):
        metric = src["metrics"][field][stage]
        pair = values[2 * i : 2 * i + 2]
        if "mismatches" in metric:
            require(
                pair == [f"{n:,} 件" for n in metric["mismatches"]],
                "category mismatches",
            )
        else:
            for text, key in zip(pair, ("coarse_norm", "fine_norm"), strict=True):
                require(
                    math.isclose(float(text), metric[key], rel_tol=5.01e-6),
                    "wrong norm",
                )
    require(
        page.inner_text("#checks b") == ("合格" if cell["meets"] else "未達"),
        "wrong verdict",
    )


def inspect(page, width, path, data):
    errors = []
    page.on("pageerror", lambda err: errors.append(str(err)))
    page.on(
        "request",
        lambda req: (
            errors.append(req.url) if req.url.startswith(("http:", "https:")) else None
        ),
    )
    page.goto(path.resolve().as_uri())
    page.set_default_timeout(4000)
    require(
        page.locator("#scores tbody tr").count() == len(data["cases"]), "case count"
    )
    if "initial" in data:
        initial = next(
            (c for c in data["cases"].values() if c["candidate"]),
            data["cases"][data["initial"]],
        )
        require(page.inner_text("#name") == initial["name"], "wrong initial comparison")
    for mode, case in data["cases"].items():
        scores = page.locator("#row-" + mode + " td").all_text_contents()

        def score(key, size, case=case):
            return f"{case[key]} / {size}" if case.get(key) is not None else "—"

        require(
            scores
            == [
                case["name"],
                score("common", 22),
                score("passed", 154),
                score("smaller", 8),
                f"{case['total']:,}",
            ],
            "score table",
        )
        if mode == "baseline":
            continue
        page.click(f"button[data-mode={mode}]")
        require(page.inner_text("#name") == case["name"], "wrong heading")
        if mode in data.get("notes", {}):
            require(page.inner_text("#help") == data["notes"][mode], "wrong condition")
        require(
            (page.inner_text("#decision") == "改善候補") == case["candidate"],
            "eligibility",
        )
        require(page.is_visible("#detail") == ("metrics" in case), "incomplete case")
        if "metrics" not in case:
            continue
        issues = page.locator("#issues button")
        require(issues.count() == len(case["failures"]), "failure count")
        for i, (field, stage) in enumerate(case["failures"]):
            issues.nth(i).click()
            check_detail(page, data, case, field, stage)
        bars = page.locator("#bars .bar")
        require(bars.count() == 8, "missing comparison")
        for i, (field, stage, _, before, after, change, smaller) in enumerate(
            case["gaps"]
        ):
            bar = bars.nth(i)
            require(
                math.isclose(
                    float(bar.locator("b").text_content().rstrip("%")),
                    100 * change,
                    abs_tol=5.001e-6,
                )
                and (bar.locator("b").get_attribute("class") == "pass") == smaller
                and smaller == (after < before),
                "wrong chart value",
            )
            if width == 1280 or i in (0, 7):
                bar.locator("button").click()
                check_detail(page, data, case, field, stage)
        page.select_option("#field", "contact_status")
        page.click("#buttons [data-stage=reverse]")
        check_detail(page, data, case, "contact_status", "reverse")
        require(
            page.evaluate("document.documentElement.scrollWidth <= innerWidth"),
            "horizontal overflow",
        )
    page.locator("summary").click()
    require(
        page.evaluate("document.documentElement.scrollWidth <= innerWidth"),
        "expanded overflow",
    )
    with page.expect_download() as outcome:
        page.click("#csv")
    download = outcome.value
    require(download.suggested_filename == "C-01-closed-loading.csv", "download name")
    rows = check_csv(download.path(), data)
    require(not errors, str(errors))
    print(width, len(data["cases"]), rows, "OK")


def verify(binary, path, data):
    from playwright.sync_api import sync_playwright

    require(path.read_bytes() == render(data), "different page")
    with sync_playwright() as manager:
        browser = manager.chromium.launch(executable_path=binary, headless=True)
        try:
            for w in (1280, 375, 320):
                page = browser.new_page(
                    viewport={"width": w, "height": 850}, offline=True
                )
                inspect(page, w, path, data)
                page.close()
        finally:
            browser.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--browser", type=Path)
    args = parser.parse_args()
    verify(args.browser, PAGE, catalog(read(OUT)))
