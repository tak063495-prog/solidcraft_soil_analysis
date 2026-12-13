"""Verify the saved slip map offline, including both histories at every step."""

import argparse
import csv
import json
import math
from pathlib import Path

from map_data import render
from playwright.sync_api import sync_playwright

d = Path(__file__).resolve().parent
cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("browser", type=Path, help="Path to Edge or Chromium")
args = cli.parse_args()
if not __debug__:
    raise RuntimeError("assertions required")
assert render() == (d / "slip-map.html").read_text(encoding="utf8")
with sync_playwright() as p:
    browser = p.chromium.launch(executable_path=args.browser, headless=True)
    page = browser.new_page(offline=True, viewport={"width": 1220, "height": 930})
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.goto((d / "slip-map.html").as_uri())
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    assert page.locator("#field").get_attribute("data-count") == "0"
    assert page.locator("#peak").inner_text().startswith("1.205")
    assert page.locator("#now").inner_text() == "832"
    page.locator("#field").focus()
    old = page.locator("#cursor").inner_text()
    page.keyboard.press("ArrowRight")
    assert old != page.locator("#cursor").inner_text()
    page.locator("#center").click()
    assert old == page.locator("#cursor").inner_text()
    with page.expect_download() as download:
        page.locator("#csv").click()
    assert download.value.suggested_filename == "c02-slip-area.csv"
    with download.value.path().open(encoding="utf8", newline="") as f:
        exported = list(csv.DictReader(f))
    assert len(exported) == 53
    with page.expect_download() as download:
        page.locator("#ruleCsv").click()
    assert download.value.suggested_filename == "c02-slip-rules.csv"
    with download.value.path().open(encoding="utf8", newline="") as f:
        comparisons = list(csv.DictReader(f))
    assert len(comparisons) == 318
    with page.expect_download() as download:
        page.locator("#commonCsv").click()
    assert download.value.suggested_filename == "c02-common-mesh.csv"
    with download.value.path().open(encoding="utf8", newline="") as f:
        uniform = list(csv.DictReader(f))
    assert len(uniform) == 53
    page.select_option("#meshMethod", value="budget")
    with page.expect_download() as download:
        page.locator("#commonCsv").click()
    assert download.value.suggested_filename == "c02-budget.csv"
    with download.value.path().open(encoding="utf8", newline="") as f:
        reduced = list(csv.DictReader(f))
    assert len(reduced) == 53
    budget = json.loads((d / "budget-rule.json").read_bytes())
    page.select_option("#meshMethod", value="mesh")
    common = json.loads((d / "common-mesh.json").read_bytes())["series"]
    fixed = json.loads((d / "spatial.json").read_bytes())
    rotated = json.loads((d / "sliding-frame.json").read_bytes())

    def by_step(report):
        return {(r["case"], r["step"]): r["rules"] for r in report["rows"]}

    before, after = by_step(fixed), by_step(rotated)
    bands = json.loads((d / "slip-area.json").read_bytes())
    radial = json.loads((d / "radial-guard.json").read_bytes())

    def check_span(element, lower, upper, unit):
        lo = math.floor(lower * 1000) / 1000
        hi = math.ceil(upper * 1000) / 1000
        assert page.locator(element).inner_text() == f"{lo:.3f} 〜 {hi:.3f} {unit}"

    for sign in ("plus", "minus"):
        label = "plus-860" if sign == "plus" else "minus"
        verified = json.loads((d / f"{label}-passive.json").read_bytes())
        page.select_option("#side", value=sign)
        case = common[label]
        page.select_option("#meshMethod", value="budget")
        page.locator("#showPeak").click()
        peak = 860 if sign == "plus" else 849
        assert int(page.locator("#now").inner_text()) == peak
        assert "参考値" in page.locator("#meshNote").inner_text()
        page.select_option("#meshMethod", value="mesh")
        assert int(page.locator("#now").inner_text()) == peak
        page.locator("#showPeak").click()
        assert page.locator("#now").inner_text() == "839"
        page.locator("#showOnset").click()
        assert page.locator("#now").inner_text() == "830"
        assert "992" in page.locator("#startBounds").inner_text()
        assert page.locator("#seriesBars button").count() == len(case["rows"])
        page.locator("#seriesBars button").last.click()
        assert page.locator("#meshNext").is_disabled()
        assert "参考値" in page.locator("#meshNote").inner_text()
        page.locator("#meshBack").click()
        assert int(page.locator("#now").inner_text()) == case["rows"][-2]["step"]
        guard = {r["step"]: r for r in radial[label]["rows"]}
        for v, area in zip(verified["support"], bands[label]["rows"], strict=True):
            page.locator("#step").fill(str(v["step"]))
            assert int(page.locator("#now").inner_text()) == v["step"]
            mesh = case["rows"][v["step"] - case["rows"][0]["step"]]
            assert page.locator(
                '#seriesBars button[aria-pressed="true"]'
            ).get_attribute("data-step") == str(v["step"])
            upper = mesh["relative_upper"]
            assert page.locator("#meshError").inner_text() == (
                "—" if upper is None else f"{math.ceil(upper * 1e6) / 1e4:.4f}%"
            )
            assert page.locator("#startBounds").is_visible() == (v["step"] == 830)
            assert (
                float(page.locator("#meshAbs").inner_text())
                >= mesh["absolute_upper_m3"]
            )
            assert page.locator("#meshCount").inner_text() == format(
                case["mesh"]["points"], ","
            )
            record = uniform.pop(0)
            assert record["series"] == sign and int(record["step"]) == v["step"]
            assert int(record["points"]) == case["mesh"]["points"]
            assert (
                record["inside_continuous_prefix"]
                == str(mesh["inside_continuous_prefix"]).lower()
            )
            assert [
                float(record[k])
                for k in [
                    "duffy_x_m3",
                    "duffy_y_m3",
                    "integral_center_x_m3",
                    "integral_center_y_m3",
                    "integral_radius_m3",
                    "norm_lower_m3",
                    "absolute_upper_m3",
                ]
            ] == [
                *mesh["duffy_m3"],
                *mesh["center_m3"],
                mesh["radius_m3"],
                mesh["lower_m3"],
                mesh["absolute_upper_m3"],
            ]
            assert (
                float(record["relative_upper_ratio"])
                if record["relative_upper_ratio"]
                else None
            ) == upper
            page.select_option("#meshMethod", value="budget")
            small = budget["series"][label]["rows"][v["step"] - case["rows"][0]["step"]]
            assert int(page.locator("#now").inner_text()) == small["step"]
            assert page.locator("#meshCount").inner_text() == "342,336"
            selected = page.locator('#seriesBars button[aria-pressed="true"]')
            assert selected.get_attribute("data-step") == str(small["step"])
            assert selected.locator("b").count() == int(upper is not None)
            if upper is not None:
                assert math.isclose(
                    selected.locator("b").evaluate("b=>parseFloat(b.style.bottom)"),
                    upper * 1e5,
                    rel_tol=1e-5,
                )
            small_upper = small["relative_upper"]
            assert page.locator("#meshError").inner_text() == (
                "—"
                if small_upper is None
                else f"{math.ceil(small_upper * 1e6) / 1e4:.4f}%"
            )
            assert (
                float(page.locator("#meshAbs").inner_text())
                >= small["absolute_upper_m3"]
            )
            new = reduced.pop(0)
            assert new["series"] == sign and int(new["step"]) == small["step"]
            assert int(new["points"]) == budget["mesh"]["points"]
            assert (
                new["inside_continuous_prefix"]
                == str(small["inside_continuous_prefix"]).lower()
            )
            assert [float(new[k]) for k in list(new)[4:-1]] == [
                *small["six_m3"],
                *small["nine_m3"],
                small["rule_distance_m3"],
                *small["center_m3"],
                small["radius_m3"],
                small["lower_m3"],
                small["absolute_upper_m3"],
            ]
            assert (
                float(new["relative_upper_ratio"])
                if new["relative_upper_ratio"]
                else None
            ) == small_upper
            page.select_option("#meshMethod", value="mesh")
            count = int(page.locator("#field").get_attribute("data-count"))
            assert v["positive_min"] <= count <= v["positive_max"], (v, count)
            output = exported.pop(0)
            key = label, v["step"]
            shown = page.locator("#rules tr").evaluate_all(
                "rows=>rows.map(r=>Array.from(r.cells,c=>c.textContent))"
            )
            assert len(shown) == 6
            for visible, (name, old_rule) in zip(
                shown, before[key].items(), strict=True
            ):
                row = comparisons.pop(0)
                assert row["series"] == sign and int(row["step"]) == key[1]
                assert row["rule"] == name and int(row["points"]) == old_rule["points"]
                assert visible[:2] == [
                    name.replace("D", "深さ "),
                    format(old_rule["points"], ","),
                ]
                values = (
                    old_rule["frozen_max"],
                    old_rule["path_max"],
                    after[key][name]["path_max"],
                )
                for column, expected, shown_value in zip(
                    ("frozen", "additive", "directional"),
                    values,
                    visible[2:],
                    strict=True,
                ):
                    raw = row[column + "_upper_ratio"]
                    if expected is None:
                        assert not raw and shown_value == "—"
                    else:
                        assert float(raw) == expected
                        assert (
                            shown_value == f"{math.ceil(expected * 100000) / 1000:.3f}"
                        )
            assert (
                output["series"] == sign
                and int(output["step"]) == v["step"] == area["step"]
            )
            n = bands[label]["total_units_per_m2"]
            low, high = [100 * area[k] / n for k in ("lower", "upper")]
            check_span("#footprint", low, high, "%")
            assert (
                float(output["area_min_pct"]) == low
                and float(output["area_max_pct"]) == high
            )
            a, b = [1e6 * area[k] for k in ("midpoint_min_m", "midpoint_max_m")]
            check_span("#midpoint", a, b, "μm")
            assert (
                float(output["center_min_um"]) == a
                and float(output["center_max_um"]) == b
            )
            center = page.evaluate(
                "i=>value(.5,.5,i)", int(v["step"]) - bands[label]["rows"][0]["step"]
            )
            assert a <= center <= b
            if v["step"] in guard:
                r = guard[v["step"]]
                check_span("#dist", r["lower_nm"], r["upper_nm"], "nm")
                assert float(output["distance_min_nm"]) == r["lower_nm"]
                assert ("外側" in page.locator("#gate").inner_text()) == (
                    r["after"] == "outside"
                )
        assert page.locator("#next").is_disabled()
    page.set_viewport_size({"width": 375, "height": 844})
    page.locator(".picks button").filter(has_text="848").click()
    assert page.locator("#now").inner_text() == "848"
    assert page.locator("#qNow").inner_text() == "負 848"
    page.locator("#qNext").click()
    assert "参考値" in page.locator("#caption").inner_text()
    page.locator("#qPrev").click()
    assert page.locator("#now").inner_text() == "848"
    assert not comparisons
    assert not uniform
    assert not reduced
    page.select_option("#meshMethod", value="budget")
    page.locator("#showPeak").click()
    assert page.locator("#now").inner_text() == "849"
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    page.locator("#showOnset").click()
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    page.locator("#seriesBars button[data-step='848']").click()
    assert page.locator("#now").inner_text() == "848"
    page.select_option("#overlay", value="Q10")
    assert page.locator("#field").get_attribute("data-count") == "14"
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    page.select_option("#overlay", value="none")
    assert page.locator("#field").get_attribute("data-count") == "0"
    page.locator("#prev").click()
    assert page.locator("#now").inner_text() == "847"
    assert not errors, errors
    browser.close()
    print("All 53 steps verified.")
