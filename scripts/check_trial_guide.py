"""Check both sides of the five guided comparisons against the actual frames."""

import json
import re


def inspect(page, folder, width):
    file = folder / "index.html"
    rows = json.loads(
        re.search(
            r"^const samples=(.+);$", file.read_text(encoding="utf8"), re.MULTILINE
        )[1]
    )
    refined = '<span class="tag">1.0.1</span>' in file.read_text(encoding="utf8")
    cases = [
        ((0, 0), (0, 2), "min_total_z_mm", "mm", "-0.014788"),
        (
            (1, 0),
            (1, 2),
            "min_total_z_mm",
            "mm",
            "-0.104524" if refined else "-0.103567",
        ),
        ((2, 2), (2, 3), "opening_percent", "%", "-100.0"),
        ((2, 3), (3, 3), "max_total_norm_mm", "mm", "-0.000107"),
        ((4, 7), (4, 8), "effective_contact_kpa", "kPa", "+6.169595"),
    ]
    assert page.locator("#guidePick option").count() == len(cases)
    assert not page.is_visible("#guide")
    page.click("#guideStart")
    for n, (a, b, key, unit, delta) in enumerate(cases):
        assert page.input_value("#guidePick") == str(n)
        assert page.is_disabled("#guidePrev") == (n == 0)
        assert page.is_disabled("#guideNext") == (n == 4)
        assert delta in page.inner_text("#guideDelta")
        assert ("ポイント" if unit == "%" else unit) in page.inner_text("#guideDelta")
        for k, (j, i) in enumerate((a, b)):
            button = "#guide" + "AB"[k]
            if k:
                page.click(button)
            assert page.url.endswith(f"#guide/{n + 1}/{k}")
            assert page.locator("#guide [aria-pressed=true]").count() == 1
            assert page.get_attribute(button, "aria-pressed") == "true"
            assert (
                page.locator("#samples button").nth(j).get_attribute("aria-pressed")
                == "true"
            )
            assert (
                page.locator("#graph button").nth(i).get_attribute("aria-pressed")
                == "true"
            )
            s = rows[j]
            frame = s["frames"][i]
            if key == "min_total_z_mm":
                assert frame["min_total_z_node"] == 11
            label = format(frame[key], ".1f" if unit == "%" else ".6f") + " " + unit
            assert page.inner_text(button + " b") == label
            assert page.inner_text("#key") == frame["name"]
            assert (
                page.get_attribute("#report", "href")
                == f"{s['id']}/report.html?step={i}"
            )
            assert (
                page.get_attribute("#sheetLink", "href")
                == f"sheet.html#{s['id']}/{i}/0"
            )
            assert page.evaluate("document.documentElement.scrollWidth") <= width
        if n != 4:
            page.click("#guideNext")
    page.click("#guidePrev")
    page.click("#guideB")
    page.reload()
    assert page.input_value("#guidePick") == "3"
    assert page.get_attribute("#guideB", "aria-pressed") == "true"
    assert page.get_attribute("#report", "href") == "WetRefined/report.html?step=3"
    page.click("#guideClose")
    assert page.url.endswith("#stage/WetRefined/3")
    assert page.is_visible("#guideStart") and not page.is_visible("#guide")
    page.locator("#changes > summary").click()
    page.wait_for_url("**#stage/WetRefined/3/from/*")
    page.click("#guideStart")
    page.select_option("#guidePick", "2")
    page.click("#guideB")
    page.focus("#guideA")
    page.keyboard.press("Enter")
    assert page.locator("#guideA:focus").count() == 1
    assert page.url.endswith("#guide/3/0")
    assert page.inner_text("#key") == "open"
    page.locator("#graph button").first.click()
    assert page.url.endswith("#stage/WetCycle/0") and not page.is_visible("#guide")
    page.goto(file.as_uri() + "#guide/6/1")
    page.reload()
    assert page.is_visible("#guideStart") and page.inner_text("#code").endswith(
        "Column"
    )
    page.goto(file.as_uri())
    page.reload()
