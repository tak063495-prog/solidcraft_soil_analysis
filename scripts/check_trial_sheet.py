"""Exercise result sheets against the original stage rows and node vectors."""

import csv
import io
import json
import math
import re


def download(page, selector):
    with page.expect_download() as saved:
        page.click(selector)
    return list(
        csv.DictReader(io.StringIO(saved.value.path().read_bytes().decode("utf-8-sig")))
    )


def variance(page):
    assert page.locator("#cells polygon").count() == 1600
    assert "1,550" in page.inner_text("#intro") and "50" in page.inner_text("#intro")
    for value in ("3.622220", "1.500665"):
        assert value in page.inner_text("body")
    rows = download(page, "#csv")
    assert len(rows) == 1600
    changes = []
    for i, r in enumerate(rows, 1):
        assert int(r["prism"]) == i
        changes.append(int(r["full_ceil_pm"]) - int(r["one_ceil_pm"]))
        assert int(r["full_minus_one_rounded_pm"]) == changes[-1]
    assert sum(d > 0 for d in changes) == 50 and sum(d < 0 for d in changes) == 1550
    page.click("#increase")
    peak = int(page.input_value("#id"))
    assert changes[peak - 1] == max(changes)
    page.click("#next")
    after = int(page.input_value("#id"))
    assert after != peak and changes[after - 1] > 0
    page.select_option("#mode", "full")
    page.check("#local")
    page.reload()
    assert page.input_value("#mode") == "full" and page.is_checked("#local")
    assert page.input_value("#id") == str(after)
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")


def check_csv(rows, sample, start):
    vectors = sample["displacements_m"]
    for i, (row, frame) in enumerate(zip(rows, sample["frames"], strict=True)):
        assert (
            row["sample"] == sample["id"]
            and row["fingerprint"] == sample["fingerprint"]
        )
        assert row["stage"] == frame["name"] and int(row["frame_index"]) == i
        assert int(row["reference_frame"]) == start
        for k in (
            "max_total_norm_mm",
            "max_total_norm_node",
            "min_total_z_mm",
            "min_total_z_node",
            "opening_percent",
            "sliding_percent",
            "effective_contact_kpa",
            "independent_relative_force_residual",
        ):
            if frame.get(k) is None:
                assert not row[k]
            else:
                assert float(row[k]) == frame[k]
        distances = [
            math.dist(a, b) * 1000
            for a, b in zip(vectors[start], vectors[i], strict=True)
        ]
        best = max(distances)
        assert math.isclose(float(row["max_travel_mm"]), best, rel_tol=2e-15)
        if best == 0:
            assert not row["max_travel_node"]
        else:
            j = int(row["max_travel_node"])
            assert 0 <= j < len(distances) and math.isclose(
                distances[j], best, rel_tol=2e-15
            )


def inspect(home, folder, width):
    (data,) = re.findall(
        r"^const samples=(.+);$",
        (folder / "index.html").read_text(encoding="utf8"),
        re.MULTILINE,
    )
    samples = json.loads(data)
    with home.expect_popup() as event:
        home.locator("#sheetLink").click()
    page = event.value
    page.set_viewport_size({"width": width, "height": 900})
    page.wait_for_selector("#rows button")
    base = (folder / "sheet.html").as_uri()
    assert page.url == home.locator("#sheetLink").evaluate("a=>a.href")
    assert page.locator("#sample option").count() == 5
    total = 0
    for j, s in enumerate(samples):
        page.select_option("#sample", str(j))
        assert page.inner_text("#title") == s["title"]
        assert page.inner_text("#fingerprint") == s["fingerprint"]
        assert page.locator("#rows button").count() == len(s["frames"])
        for i, f in enumerate(s["frames"]):
            page.select_option("#from", str(i))
            export = download(page, "#export")
            check_csv(export, s, i)
            total += len(export)
            snapshots = page.evaluate("""()=>{
            const byId=id=>document.getElementById(id);
            return [...byId('rows').rows].map((_,k)=>{
              byId('rows').rows[k].querySelector('button').click();
              return [location.hash,byId('to').value,byId('swap').disabled,
                byId('node').getAttribute('href'),byId('move').innerText,
                byId('normNode').textContent,byId('zNode').textContent,
                byId('rows').rows[k].querySelector('button').getAttribute('aria-current'),
                document.documentElement.scrollWidth>innerWidth];
            });
            }""")
            for k, (row, snap) in enumerate(zip(export, snapshots, strict=True)):
                assert snap[:3] == [f"#{s['id']}/{k}/{i}", str(k), i == k]
                assert snap[7:] == ["step", False]
                node = row["max_travel_node"]
                if node:
                    assert snap[3].endswith(
                        f"#stage/{s['id']}/{k}/from/{i}/node/{node}/norm/iso/auto"
                    )
                else:
                    assert snap[3] is None
                assert math.isclose(
                    float(snap[4].split()[0]),
                    float(row["max_travel_mm"]),
                    abs_tol=5.00001e-6,
                )
                assert snap[5:7] == [
                    "節点 " + row["max_total_norm_node"],
                    "節点 " + row["min_total_z_node"],
                ]
            if width >= 1000:
                pdf = page.pdf(prefer_css_page_size=True)
                assert len(re.findall(rb"/Type\s*/Page\b", pdf)) == 1
        page.select_option("#from", "0")
        page.click("#swap")
        assert page.input_value("#from") == str(len(s["frames"]) - 1)
        assert page.input_value("#to") == "0"
    assert total == 197
    page.goto(base + "#WetCycle/3/2")
    page.reload()
    assert page.input_value("#from") == "2" and page.input_value("#to") == "3"
    page.evaluate("window.print=()=>{window.printRequested=true}")
    page.click("#print")
    assert page.evaluate("window.printRequested")
    page.click("#node")
    page.wait_for_selector("#moveNode")
    assert page.url.startswith(
        (folder / "index.html").as_uri() + "#stage/WetCycle/3/from/2/node/"
    )
    assert page.input_value("#moveNode") == page.url.split("/node/")[1].split("/")[0]
    assert page.locator("#sheetLink").get_attribute("href") == "sheet.html#WetCycle/3/2"
    for key in ("WetCycle/22/0", "Column/1/-2", "WetRefined/1/2/3", "Unknown/1/2"):
        page.goto(base + "#" + key)
        page.wait_for_function("document.querySelector('#from').value==='0'")
        assert page.input_value("#sample") == "0" and page.input_value("#to") == "1"
    page.close()
    print(width, "verified 197 stage pairs and result sheet exports", flush=True)
