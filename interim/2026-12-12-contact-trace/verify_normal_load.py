"""Exercise 25 selectable nodes and two 182-step histories offline."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from normal_load_view import HERE, render
from playwright.sync_api import sync_playwright


def verify(page, width, images):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.goto((HERE / "normal-load.html").as_uri())
    data = json.loads(page.locator("#data").text_content())
    assert not errors and page.locator("#step").input_value() == "3771", errors
    assert "157" in page.locator("#node").text_content()
    if images:
        page.screenshot(path=images / f"nodal-{width}.png", full_page=True)
    page.locator("#miss").click()
    assert page.locator("#step").input_value() == "3607"
    assert "ゼロ" in page.locator("#flag").inner_text()
    page.locator("#side").select_option("minus")
    assert page.locator("#step").input_value() == "3607"
    page.locator("#early").click()
    assert page.locator("#step").input_value() == "3547"
    assert page.locator("#matrix button").count() == 25
    page.locator("#matrix button").first.click()
    q = page.locator("#node").text_content()
    page.locator("#slider").press("End")
    assert page.locator("#node").text_content() == q
    for sign, source in data.items():
        page.locator("#side").select_option(sign)
        for key in ("sample", "difference", "force"):
            page.locator("#mode").select_option(key)
            # Dispatch normal input events in order, including intervals with no Q6 load.
            recorded = page.evaluate("""() => {
              const slider=document.getElementById('slider');
              const cells=Array.from(document.querySelectorAll('#matrix button'));
              return Array.from({length:Number(slider.max)+1},(_,i)=>{
                slider.value=i;slider.dispatchEvent(new Event('input',{bubbles:true}));
                return [Number(document.getElementById('step').value),
                  cells.map(b=>[Number(b.dataset.node),Number(b.title.split(/\\s+/)[2])])];
              });
            }""")
            assert len(recorded) == 182
            for record, (step, cells) in zip(source["rows"], recorded, strict=True):
                assert step == record["step"]
                values = (
                    np.array(record["sample"]) - record["force"]
                    if key == "difference"
                    else np.array(record[key])
                )
                reference = dict(zip(source["ids"], values * 1000, strict=True))
                assert {k for k, _ in cells} == set(reference)
                np.testing.assert_allclose(
                    [x for k, x in cells],
                    [reference[k] for k, x in cells],
                    rtol=5.1e-7,
                    atol=1e-14,
                )
            assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
        page.locator("#largest").click()
        assert page.locator("#step").input_value() == "3771"
        assert page.locator("#node").text_content() == "節点 157"
    page.locator("#track").click(position={"x": 2, "y": 12})
    assert int(page.locator("#slider").input_value()) < 3
    page.locator("#step").select_option("3718")
    page.locator("#peak").click()
    assert "159" in page.locator("#node").text_content()
    with page.expect_download() as pending:
        page.locator("#export").click()
    downloaded = pending.value
    assert downloaded.suggested_filename == "c02-normal-load.csv"
    with downloaded.path().open(newline="", encoding="utf8") as f:
        lines = list(csv.reader(f))
    assert len(lines) == 9101
    it = iter(lines[1:])
    for sign, source in data.items():
        for row in source["rows"]:
            for i, node in enumerate(source["ids"]):
                q, f = row["sample"][i], row["force"][i]
                line = next(it)
                assert line[:4] == [sign, str(row["step"]), row["stage"], str(node)]
                assert list(map(float, line[4:])) == [
                    *source["xy"][i],
                    f,
                    q,
                    q - f,
                    row["radius"],
                ]
    assert not errors, errors
    print(width, "364 frames x 3 modes and 9100 CSV rows checked", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    cli.add_argument("--shots", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("assertions required")
    assert render() == (HERE / "normal-load.html").read_bytes()
    with sync_playwright() as driver:
        browser = driver.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375):
            page = browser.new_page(
                offline=True, viewport={"width": width, "height": 920}
            )
            verify(page, width, args.shots)
            page.close()
        browser.close()
