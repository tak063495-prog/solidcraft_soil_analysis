"""Inspect the offline validation page, its interval readout and both CSV exports."""

import csv
import io


def download(page, selector):
    with page.expect_download() as file:
        page.locator(selector).click()
    return list(
        csv.reader(io.StringIO(file.value.path().read_text(encoding="utf-8-sig")))
    )


def inspect(context, folder, width):
    page = context.new_page()
    page.set_viewport_size({"width": width, "height": 860})
    page.goto((folder / "index.html").as_uri())
    page.locator("#validation").click()
    page.wait_for_url((folder / "validation.html").as_uri())
    assert page.locator("#runs tr").count() == 6
    assert "100.0000000%" in page.locator("#loadNumbers").inner_text()
    assert page.locator("#graph circle").count() > 10
    page.locator("#limit").click()
    assert "99.9454279%" in page.locator("#loadNumbers").inner_text()
    assert "途中まで" in page.locator("#runs tr.chosen").inner_text()
    page.locator("#slope summary").click()
    assert (
        "4400.000" in page.locator("#static").inner_text()
        and "19,200" in page.locator("#static").inner_text()
    )
    assert "1.398" in page.locator("#exclusion").inner_text()
    for index in range(6):
        page.locator("#path").select_option(index=index)
        assert page.locator("#runs tr.chosen").count() == 1
        assert (
            page.locator("#graph circle").count()
            == int(page.locator("#runs tr.chosen td").nth(3).inner_text()) + 1
        )
    assert page.locator("#method").input_value() == "d5"
    page.locator("[data-step='829']").click()
    assert "対象外" in page.locator("#read").inner_text()
    page.locator("#forward").click()
    assert (
        page.locator("#pick").input_value() == "830"
        and "両基準内" in page.locator("#read").inner_text()
    )
    page.locator("#side").select_option("minus")
    page.locator("#peak").click()
    assert page.locator("#pick").input_value() == "1047"
    assert "0.0245009" in page.locator("#read").inner_text()
    page.locator("#method").select_option("d4")
    assert "0.0975227%" in page.locator("#totals").inner_text()
    page.locator("[data-step='4156']").click()
    page.locator("#forward").click()
    assert page.locator("#scrub").input_value() == "4156"
    page.locator("#contact summary").click()
    assert "0.1091210%" in page.locator("#strict").inner_text()
    assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    assert not page.locator("a").evaluate_all(
        "arr=>arr.some(x=>!x.href.startsWith('file:'))"
    )
    for link in page.locator("a").all():
        href = link.get_attribute("href")
        if href.startswith("#"):
            assert page.locator(href).count() == 1
        else:
            assert (folder / href).is_file()
    if width >= 1000:
        page.locator("#method").select_option("d5")
        history = download(page, "#loadCSV")
        assert len(history) == 1 + sum(
            int(v) for v in page.locator("#runs tr td:nth-child(4)").all_inner_texts()
        )
        assert float(history[-1][3]) < 100 and all(
            float(r[-1]) < 1e-9 for r in history[1:]
        )
        rows = download(page, "#slipCSV")
        assert len(rows) == 1 + 4156 * 4
        for i, row in enumerate(rows[1:]):
            side = "minus" if i >= 8312 else "plus"
            k = i // 2 % 4156 + 1
            assert row[:5] == ["d5", "d6", side, str(k), "signed" if i % 2 else "field"]
            if k <= 829:
                assert row[5:8] == ["", "0.000000", "0.000000"]
            else:
                assert 0 <= float(row[5]) <= 0.1
                assert float(row[7]) >= 1000 or float(row[6]) <= 1
        assert sum(row[-1] == "両基準内" for row in rows) == 66
    page.close()
    print(f"Offline validation {width}px OK", flush=True)
