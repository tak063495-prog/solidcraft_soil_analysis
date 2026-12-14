"""Exercise all C-01 factor choices and recheck each downloaded number offline."""

import argparse
import csv
from pathlib import Path

from factor_view import PAGE, payload, render
from playwright.sync_api import sync_playwright


def export(data, path):
    with path.open(encoding="utf8", newline="") as source:
        rows = list(csv.DictReader(source))
    if len(rows) != 704:
        raise ValueError("missing CSV rows")
    it = iter(rows)
    for study in data["studies"]:
        for name, group in zip(data["fields"], study["cells"], strict=True):
            for stage, cell in zip(data["windows"], group, strict=True):
                row = next(it)
                assert (row["case"], row["field"], row["stage"]) == (
                    study["id"],
                    name,
                    stage,
                )
                assert int(row["pass"]) == int(cell["pass"])
                for key in ("coarse_norm", "fine_norm", "cosine", "observed_order"):
                    assert (float(row[key]) if row[key] else None) == cell.get(key)
                assert [
                    int(row[k])
                    for k in ("coarse_mismatches", "fine_mismatches")
                    if row[k]
                ] == cell.get("mismatches", [])


def verify(page, data, width):
    errors = []
    page.on("pageerror", lambda err: errors.append(str(err)))
    page.goto(PAGE.as_uri())
    assert page.locator("#field").input_value() == "reaction"
    assert page.locator("#stage").input_value() == "recontact"
    assert page.locator("#scores tr").count() == 4
    assert page.locator("#issues button").count() == sum(
        len(r["score"]["issues"]) for r in data["studies"]
    )
    choices = page.evaluate("""() => {
        const field=document.querySelector('#field'),stage=document.querySelector('#stage');
        const seen=[];
        for(const x of field.options){
            field.value=x.value;
            field.dispatchEvent(new Event("change"));
            for(const y of stage.options){
                stage.value=y.value;
                stage.dispatchEvent(new Event("change"));
                const rows=Array.from(document.querySelectorAll('#bars tr'));
                seen.push([x.value,y.value,rows.map(r=>r.querySelector('.tag').textContent),
                    !document.getElementById("detail").hidden,document.documentElement.scrollWidth>innerWidth,
                    Array.from(document.querySelectorAll('#bars .bar span')).length]);
            }
        }
        return seen;
    }""")
    assert len(choices) == 176
    for name, stage, results, visible, overflow, bars in choices:
        i, j = list(data["fields"]).index(name), list(data["windows"]).index(stage)
        assert results == [
            "合格" if s["cells"][i][j]["pass"] else "未達" for s in data["studies"]
        ]
        assert visible == (name in data["effects"])
        assert not overflow and bars == 8, (width, name, stage)
    for button in page.locator("#issues button").all():
        button.click()
        assert "未達" in page.locator("#bars").inner_text()
    page.locator("#field").select_option("plastic_dissipation")
    page.locator("#stage").select_option("common")
    assert page.locator("#effects tr").count() == 4
    with page.expect_download() as pending:
        page.locator("#csv").click()
    export(data, pending.value.path())
    assert not errors, errors
    print(width, "176 choices and 704 CSV rows verified")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    data = payload()
    assert render(data) == PAGE.read_bytes()
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375, 320):
            page = browser.new_page(
                viewport={"width": width, "height": 890}, offline=True
            )
            verify(page, data, width)
            page.close()
        browser.close()
