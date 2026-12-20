"""Inspect the offline validation page, its interval readout and CSV exports."""

import csv
import hashlib
import io

ARCHIVED_BETA212 = "7d7b0353293ab7f205e7a674396848d689504f66fe7d5265cfd428c5d5139a4b"
ARCHIVED_BETA211 = "380797f579df38d7f63393f2a2de8b36e5052eb88dfb91b9c30881ea91f68ba1"
ARCHIVED_BETA210 = "d9f1c5ebd59c0ebff91f627deec3ad08f1ef32f8a462c6662fd970a4166d6faa"
ARCHIVED_BETA29 = "cc84a43737fc5dcf6da0efca31e2a0e225a2d6d9c4e7a6fbc32822c5027f86d2"
ARCHIVED_BETA28 = "4a0645752792d3a6b49c7a21495fb1df7b34b32b8b2c4d1f3a45a2b468993512"
ARCHIVED_BETA27 = "e848cd87ebd402a6b6c09f37090fc1b6e449cb5decf6498b07dd057779f2e1f2"
ARCHIVED_BETA26 = "202e074a3f6e1b6dc1d80515aada864fb22508cded3e38e3103203b775c7a5bb"
ARCHIVED_BETA25 = "fb446d1f5e1fc74b838585a41d61c62b190bbe2069c50a6e3ff6505448840d67"
ARCHIVED_BETA24 = "59c7360a0c62b690e7d9a60f73a4876eb781699f48f44bff8a3b1754ef6f3df4"
ARCHIVED_BETA23 = "e021dfc02efd8f4c28e8bdacf70c155202c9bb87ea80733f17abd402e623d001"
ARCHIVED_BETA22 = "bfd65b770d196dd33378ddcc0006d76ffcc6069e185cbd27bac8a71ba5ffc3bd"
ARCHIVED_BETA21 = "d484d020d1a91fd6668955c74676fa0cac1364a119017745a8b47f85081c7cea"
ARCHIVED_BETA2 = "3eefe67be35c7ca642c865e0753ad7909188d4394e3b9d67ea25cf16405684ae"


def download(page, selector):
    with page.expect_download() as file:
        page.locator(selector).click()
    return list(
        csv.reader(io.StringIO(file.value.path().read_text(encoding="utf-8-sig")))
    )


def inspect_studies(page, width):
    pick = page.locator("#studyPick")
    assert pick.input_value() == "halfB"
    assert page.locator("#studyRows tr").count() == 11
    assert "2.47712%" in page.inner_text("#studyChange")
    assert "100.0000000%" in page.inner_text("#studyRead")
    assert "54 通り" in page.inner_text("#studyStop")
    total = 0
    for i in range(11):
        pick.select_option(index=i)
        row = page.locator("#studyRows tr.chosen")
        n = int(row.locator("td").nth(2).inner_text())
        total += n
        assert page.locator("#studyGraph circle").count() == n + 1
        assert page.locator("#studyRange").input_value() == str(n)
        page.locator("#studyRange").fill("1")
        assert "増分 1 /" in page.inner_text("#studyRead")
    if width >= 1000:
        rows = download(page, "#studyCSV")
        assert len(rows) == total + 1 == 1305
        seen = {}
        for row in rows[1:]:
            key = row[0]
            seen[key] = seen.get(key, 0) + 1
            assert len(row) == 13 and seen[key] == int(row[3])
            assert 0 < float(row[4]) <= 1
            assert all(0 <= float(x) < 1e-9 for x in row[6:8])
            if row[9]:
                assert row[4] == row[8] == "1"
                assert 0 <= float(row[10]) and 0 <= float(row[11])
                assert 0 <= int(row[12]) < 661
            else:
                assert row[10:] == ["", "", ""]
        assert len(seen) == 11 and seen["halfB"] == 185
        common = download(page, "#commonCSV")
        assert len(common) == 381
        last = {}
        for parent, child, load, rel, mm, idx in common[1:]:
            assert parent in seen and child in seen
            assert last.get(child, 0) < float(load) <= 1
            assert float(rel) >= 0 and float(mm) >= 0 and 0 <= int(idx) < 661
            last[child] = float(load)
        assert last == {
            "thirds": 0.9921875,
            "biasedA": 0.9921875,
            "guidedA": 0.9921875,
            "halfB": 1.0,
            "quarterB": 0.6796875,
        }


def inspect_work(page, width):
    assert "69 増分" in page.inner_text("#singleMidResult")
    assert "0.023038 mm" in page.inner_text("#singleMidResult")
    assert page.locator("#singleMidRows tr").count() == 13
    if width >= 1000:
        rows = download(page, "#midPathCSV")
        assert len(rows) == 14 and int(rows[1][0]) == 56
    slider = page.locator("#workAt")
    for key, n, first, ratio in (
        ("deep", 124, 15, "-0.0039250"),
        ("baseA", 68, 8, "-0.0018737"),
    ):
        page.locator("#workCase").select_option(key)
        page.locator("#workMode").select_option("2")
        assert slider.input_value() == str(n)
        page.locator("#workFirst").click()
        assert slider.input_value() == str(first) and ratio in page.inner_text(
            "#workRows"
        )
        page.locator("#workChart").click()
        assert abs(float(slider.input_value()) - n / 2) < n * 0.1
        page.locator("#workMode").select_option("0" if key == "deep" else "1")
        assert page.locator("#workFirst").is_disabled()
        slider.fill("1")
        assert page.inner_text("#workNumber") == f"1 / {n}"
    if width >= 1000:
        rows = download(page, "#workCSV")
        assert len(rows) == 2305 and all(len(row) == 8 for row in rows)
        assert {row[3] for row in rows[1:]} == {"deep", "baseA", "per_step"}
        assert [float(row[4]) for row in rows[1:5]] == [1, 10, 100, -10]


def inspect_partition(page, width):
    assert "7.7651253e-11" in page.inner_text("#revisitRows")
    page.locator("#revisitAt").fill("878")
    assert "7.4083529e-11" in page.inner_text("#revisitRows")
    if width >= 1000:
        rows = download(page, "#revisitCSV")
        assert len(rows) == 37 and all(
            float(row[2]) >= float(row[3]) > 0 for row in rows[1:]
        )
    assert "0.006043 mm" in page.inner_text("#partResult")
    assert page.locator("#restoreRows tr").count() == 6
    for key, n, peak in (("deep", 124, "4.591070%"), ("baseA", 68, "3.702809%")):
        page.locator("#partCase").select_option(key)
        slider = page.locator("#partIndex")
        assert slider.input_value() == str(n)
        assert peak in page.inner_text("#partRows")
        slider.fill("1")
        assert page.inner_text("#partNumber") == f"1 / {n}"
        page.locator("#partPeak").click()
        assert slider.input_value() == str(n)
        page.locator("#partN").select_option("2")
        assert page.locator("#partRows .chosen td").first.inner_text() == "2"
        page.locator("#partN").select_option("8")
    if width >= 1000:
        rows = download(page, "#partCSV")
        assert len(rows) == 769 and all(len(row) == 7 for row in rows)
        assert all(float(row[5]) < 1e-9 for row in rows[1::4])
        rows = download(page, "#restoreCSV")
        assert [int(row[2]) for row in rows[1:]] == [2, 4, 8, 16, 32, 64]
        assert all(
            0 <= float(row[3]) < 1e-9 and 0 <= float(row[6]) < 1e-9 for row in rows[1:]
        )


def inspect_micro(page, width):
    ids = page.locator("[id]").evaluate_all("nodes => nodes.map(n => n.id)")
    assert len(ids) == len(set(ids)), "duplicate validation IDs"
    assert "0.415368" in page.inner_text("#closureRows")
    assert "1.1919 mm" in page.inner_text("#halfNote")
    for i, value in enumerate(("563.588", "563.588", "563.392")):
        page.locator("#microWidth").select_option(str(i))
        rows = page.locator("#microRows tr")
        assert rows.count() == 5 and value in rows.first.inner_text()
        assert sum("増加" in s for s in rows.all_inner_texts()) == 2
        assert "0.01202 mm" in page.inner_text("#microNote")
    if width >= 1000:
        rows = download(page, "#microCSV")
        assert len(rows) == 36 and all(len(r) == 9 for r in rows)
        assert len({float(r[1]) for r in rows[1:]}) == 7
        assert len([r for r in rows[1:] if r[-1]]) == 10
        assert all(0 <= float(r[4]) < 1e-9 for r in rows[1:])


def inspect_independent(page, width, end):
    assert "1.0154108e-10" in page.inner_text("#terminalRows")
    assert page.locator("#rootRows tr").count() == 5
    assert page.locator("#rootPlot circle").count() == 116
    assert "0.12183 mm" in page.inner_text("#rootStats")
    for i in range(5):
        page.locator("#rootBase").select_option(str(i))
        assert page.locator("#rootRows tr.chosen td").last.inner_text() == "0.000000"
        assert ("到達していません" in page.inner_text("#rootNote")) == (i in (2, 3))
    for s, step, maximum in (("plus", 849, "0.0429893%"), ("minus", 830, "0.0524285%")):
        page.locator("#p8Sign").select_option(s)
        page.locator("#p8Worst").click()
        assert page.locator("#p8At").input_value() == str(step)
        assert maximum in page.inner_text("#p8Rows")
        page.locator("#p8At").fill(str(end))
        assert str(end) in page.inner_text("#p8Value")
    page.locator("#p8Back").click()
    assert "0.0161478%" in page.inner_text("#p8Rows")
    assert "0.1091210%" in page.inner_text("#p8Old")
    assert "0.048855%" in page.inner_text("#sampledSlip")
    assert "32.56893" in page.inner_text("#p8All")
    if width >= 1000:
        rows = download(page, "#rootsCSV")
        assert len(rows) == 117 and all(len(r) == 14 for r in rows)
        assert all(r[0] == "fixed" and float(r[2]) == 0.9855642 for r in rows[-5:])
        rows = download(page, "#p8CSV")
        assert len(rows) == 1 + 2 * (end - 829)
        assert all(0 <= int(q) <= 10**6 for r in rows[1:] for q in r[2:])
        rows = download(page, "#samplesCSV")
        assert len(rows) == 13309 and len(rows[-1]) == 9
        assert all(
            float(r[j]) <= 0.001 * float(r[3 + (j - 5) % 2])
            for r in rows[1:]
            for j in range(5, 9)
        )
        rows = download(page, "#p8Full")
        assert len(rows) == 8313 and all(0 <= float(r[2]) < 1e-10 for r in rows[1:])


def inspect_cycles(page, width, *, current=False):
    assert "1.03812535e-10" in page.inner_text("#nextProof")
    assert "9.8014292e-11" in page.inner_text("#shiftRows")
    assert "9.8062447e-11" in page.inner_text("#shiftResult")
    assert page.locator("#splitTable tr").count() == (4 if current else 3)
    if current:
        assert "98.623438%" in page.inner_text("#splitTable")
        assert page.inner_text("#splitTable").count("未到達") == 3
        assert "1.996499" in page.inner_text("#splitTable")
        assert page.locator("#guardRows tr").count() == 13
        assert "増分 878" in page.inner_text("#futureProof")
    assert "98.583897%" in page.inner_text("#splitTable")
    page.locator("#splitStep").fill("1")
    assert "NaN" not in page.inner_text("#splitTable")
    for sign in ("plus", "minus"):
        page.locator("#cycleSign").select_option(sign)
        for target, step in (
            ("cycleStart", 1040),
            ("cycleBack", 2004),
            ("cyclePeak", 1563),
            ("cycleNormal", 3604),
        ):
            page.locator("#" + target).click()
            assert page.inner_text("#cycleStep") == str(step)
            assert "NaN" not in page.inner_text("#cycleTable")
        assert "3544" in page.inner_text("#cycleNormalNote")
        page.locator("#cycleRange").fill("4156")
        assert page.inner_text("#cycleStep") == "4156"
        assert "73,728" in page.inner_text("#cycleNote")
        if current:
            assert "範囲外" in page.inner_text("#frontNote")
            page.locator("#frontPeak").click()
            assert 829 <= int(page.inner_text("#cycleStep")) <= 1051
            assert "範囲外" not in page.inner_text("#frontNote")
            if width >= 1000:
                zone = download(page, "#frontCSV")
                assert len(zone) == 224 and all(len(row) == 8 for row in zone)
                assert all(
                    sum(map(int, row[5:])) == 294912 and float(row[4]) < 1e-10
                    for row in zone[1:]
                )
            page.locator("#finePeak").click()
            assert "NaN" not in page.inner_text("#fineTable")
            assert page.locator("#fineTable tr").count() == 2
            assert page.inner_text("#cycleStep") in page.inner_text("#fineNote")
            if width >= 1000:
                dense = download(page, "#fineCSV")
                assert len(dense) == 4157 and all(len(r) == 12 for r in dense)
                assert all(
                    sum(map(int, r[4:7])) == 73728 and float(r[3]) < 1e-10
                    for r in dense[1:]
                )
                assert int(page.inner_text("#cycleStep")) == int(
                    max(dense[1:], key=lambda r: float(r[-1]))[0]
                )
    if width >= 1000:
        for button, n, cols in (
            ("#splitCSV", 217 if current else 162, 6),
            ("#cycleCSV", 4156, 13),
        ):
            rows = download(page, button)
            assert len(rows) == n + 1 and all(len(r) == cols for r in rows)
            assert all(c not in ("", "NaN", "undefined") for row in rows for c in row)


def inspect_refinement(page, width):
    assert "全荷重に到達" in page.inner_text("#localResult")
    counts = []
    for key in ("A", "B"):
        page.locator("#localSeries").select_option(key)
        n = page.locator("#localTable tr").count()
        assert n > 0 and page.locator("#localPick").input_value() == key + str(68 + n)
        counts.append(n)
        for item in ("last" + key, "halfRedo", "halfGuard"):
            page.locator("#localPick").select_option(item)
            assert "途中停止" in page.inner_text("#localResult")
    assert "98.567747%" in page.inner_text("#localLimit")
    assert "99.9973826%" in page.inner_text("#sourceTable")
    for j in (830, 868, 864):
        page.locator("#sourceRange").fill(str(j))
        assert page.inner_text("#sourceIndex") == str(j)
        assert "NaN" not in page.inner_text("#sourceText")
    for method in ("4plus", "4minus", "5plus", "5minus"):
        page.locator("#activePick").select_option(method)
        for j in (830, 876, 864):
            page.locator("#activeRange").fill(str(j))
            assert page.inner_text("#activeIndex") == str(j)
            assert page.locator("#activeTable tr").count() == 6
            assert "削減" in page.inner_text("#activeText")
    if width >= 1000:
        for button, n, cols in (
            ("#localCSV", sum(counts), 12),
            ("#sourceCSV", 780, 8),
            ("#activeCSV", 188, 9),
        ):
            rows = download(page, button)
            assert len(rows) == n + 1 and all(len(row) == cols for row in rows)
            assert all(
                cell not in ("", "NaN", "undefined") for row in rows for cell in row
            )


def inspect_progression(page, width):
    slider = page.locator("#trendRange")
    assert slider.input_value() == "864"
    assert "0.1000304%" in page.inner_text("#trendSummary")
    assert "基準超過" in page.inner_text("#trendStatus")
    for name in ("5", "p8"):
        page.locator("#trendMode").select_option(name)
        assert page.locator("#trendPlot line").count() == 17
        for j in range(852, 869):
            slider.fill(str(j))
            assert page.inner_text("#trendStep") == str(j)
            assert page.locator("#trendTable tr").count() == 8
            assert ("基準超過" in page.inner_text("#trendStatus")) == (
                name == "p8" and j in (852, 864)
            )
    if width >= 1000:
        rows = download(page, "#trendCSV")
        assert len(rows) == 35
        for j, row in enumerate(rows[1:]):
            assert len(row) == 25 and int(row[1]) == 852 + j % 17
            assert row[0] == ("p8" if j < 17 else "5")
            assert 0 < int(row[2]) <= 2 * 4**9
            assert all(
                0 <= int(a) <= int(b) for a, b in zip(row[3::2], row[4::2], strict=True)
            )


def inspect_sectors(page, width):
    mode = page.locator("#sectorMode")
    assert "251 区画" in page.inner_text("#sectorProof")
    assert "0.1000904%" in page.inner_text("#sectorProof")
    for value in ("p8", "5", "selected"):
        mode.select_option(value)
        assert page.locator("#sectorMap polygon").count() == 2048
        assert page.locator("#sectorMap polygon[fill='#a7491d']").count() == (
            251 if value == "selected" else 0
        )
        assert ("0.0022428%" if value == "5" else "94.06%") in page.inner_text(
            "#sectorDetails"
        )
    if width >= 1000:
        rows = download(page, "#sectorCSV")
        assert len(rows) == 2049 and all(len(row) == 12 for row in rows)
        assert sum(int(row[-1]) for row in rows[1:]) == 251
        for i, row in enumerate(rows[1:]):
            assert int(row[0]) == i + 1
            a, b, c, d, e, f = map(float, row[1:7])
            assert abs((c - a) * (f - b) - (d - b) * (e - a)) == 1 / 1024
            assert all(
                (x <= y if i < 1024 else x >= y) for x, y in ((a, b), (c, d), (e, f))
            )
            for j in (7, 9):
                assert 0 <= int(row[j]) <= int(row[j + 1])


def inspect(context, folder, width):
    page = context.new_page()
    page.set_viewport_size({"width": width, "height": 860})
    page.goto((folder / "index.html").as_uri())
    page.locator("#validation").click()
    page.wait_for_url((folder / "validation.html").as_uri())
    archived = (
        hashlib.sha256((folder / "validation.html").read_bytes()).hexdigest()
        == ARCHIVED_BETA2
    )
    count = 6 if archived else 9
    assert page.locator("#runs tr").count() == count
    assert "100.0000000%" in page.locator("#loadNumbers").inner_text()
    assert page.locator("#graph circle").count() > 10
    page.locator("#limit").click()
    current = page.locator("#boundaryRows").count() == 1
    latest = page.locator("#pairSelect").count() == 1
    expected = (
        "100.0000000%" if latest else ("99.9481829%" if current else "99.9454279%")
    )
    assert expected in page.inner_text("#loadNumbers")
    if latest:
        assert "99.9481829%" in page.inner_text("#warning")
        assert "0.35780%" in page.inner_text("#pathCompare")
        assert page.locator("#newPaths tr").count() == 9
        for key in ("halfGuard", "halfJoint", "half1345"):
            page.locator("#pairSelect").select_option(key)
            knot = page.locator("#pairKnot")
            assert int(knot.input_value()) == int(knot.get_attribute("max")) > 1
            knot.press("Home")
            assert "共通点 1 /" in page.inner_text("#pairText")
        if width > 800:
            rows = download(page, "#pathsCSV")[1:]
            for name in ("guards62", "joint62", "again"):
                history = [v for v in rows if v[0] == name]
                assert len(history) == 68 and float(history[-1][4]) == 1
                assert max(float(v[6]) for v in history) < 1e-9
            samples = download(page, "#pairCSV")[1:]
            assert {v[1] for v in samples} == {"halfGuard", "halfJoint", "half1345"}
            for parent, child, p, *rest in samples:
                assert all(
                    any(row[0] == k and row[4] == p for row in rows)
                    for k in (parent, child)
                )
    if current:
        assert "99.9454279%" in page.locator("#warning").inner_text()
    assert ("全自重" if latest else "途中まで") in page.locator(
        "#runs tr.chosen"
    ).inner_text()
    page.locator("#slope summary").click()
    assert (
        "4400.000" in page.locator("#static").inner_text()
        and "19,200" in page.locator("#static").inner_text()
    )
    assert "1.398" in page.locator("#exclusion").inner_text()
    for index in range(count):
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
        last_pct = float(history[-1][3])
        assert last_pct == 100 if latest else last_pct < 100
        assert all(float(r[-1]) < 1e-9 for r in history[1:])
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
    if archived:
        page.close()
        print(f"Archived beta 2 validation {width}px OK", flush=True)
        return
    page.locator("#dPeak").click()
    assert page.locator("#dStep").input_value() == "3720"
    assert "4.179448" in page.locator("#dRead").inner_text()
    page.locator("#dSide").select_option("minus")
    page.locator("#dRule").select_option("6")
    page.locator("#dPeak").click()
    assert page.locator("#dRange").input_value() == "3715"
    assert "0.652027" in page.locator("#dRead").inner_text()
    assert "0.0000307%" in page.locator("#dMax tr.chosen").inner_text()
    page.locator("#dStep").fill("829")
    page.locator("#dStep").press("Tab")
    assert page.locator("#dStep").input_value() == "830"
    page.locator("#dRange").press("End")
    assert page.locator("#dStep").input_value() == "4156"
    assert "4156" in page.locator("#dPosition").inner_text()
    assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    if width >= 1000:
        table = download(page, "#dCSV")
        assert len(table) == 1 + 2 * 3 * 3327
        for i, record in enumerate(table[1:]):
            k = i % 3327 + 830
            assert record[:4] == [
                "d" + str(4 + i // 3327 % 3),
                "corrected" if k < 858 else "adaptive",
                "plus" if i < 3 * 3327 else "minus",
                str(k),
            ]
            assert len(record) == 9 and all(float(v) >= 0 for v in record[4:])
        assert table[1 + 5 * 3327 + 3715 - 830][4] == "0.652027"
    beta21 = (
        hashlib.sha256((folder / "validation.html").read_bytes()).hexdigest()
        == ARCHIVED_BETA21
    )
    if beta21:
        assert "増分 870" in page.locator("#continuous").inner_text()
        assert "7.9453342e-11" in page.locator("#continuous").inner_text()
    else:
        if (
            hashlib.sha256((folder / "validation.html").read_bytes()).hexdigest()
            == ARCHIVED_BETA22
        ):
            assert "増分 871" in page.locator("#continuous").inner_text()
            assert "8.2945683e-11" in page.locator("#continuous").inner_text()
        else:
            assert page.locator("#fixedSuccess tr").count() == 5
            assert "1.19659%" in page.locator("#fixed130").inner_text()
            assert "0.60789%" in page.locator("#scheduleNote").inner_text()
            if width >= 1000:
                stages = download(page, "#scheduleCSV")
                assert len(stages) == 1 + 48 + 98 + 51 + 51 + 102
                assert stages[-1][:4] == ["1.3", "0.015625", "102", "1"]
                assert all(
                    0 <= float(v[5]) < 1e-9 and 0 <= float(v[6]) < 1e-9
                    for v in stages[1:]
                )
            assert "1.38971%" in page.locator("#matchedPath").inner_text()
            assert page.locator("#gravityCases tr").count() == 5
            assert "未比較" in page.locator("#gravityCases").inner_text()
            if width >= 1000:
                fixed = download(page, "#gravityCSV")
                groups = {}
                for row in fixed[1:]:
                    assert (
                        len(row) == 10
                        and 0 < float(row[3]) <= 1
                        and 0 <= float(row[5]) < 1e-9
                    )
                    groups[row[0], row[1]] = row
                assert len(groups) == 10
                for last in groups.values():
                    assert (last[6] == "1") == (float(last[3]) == 1)
                    if last[6] == "0":
                        assert last[7:] == ["", "", ""]
            digest = hashlib.sha256(
                (folder / "validation.html").read_bytes()
            ).hexdigest()
            old = digest == ARCHIVED_BETA23
            if old:
                end, residual = 872, "9.2948781e-11"
            elif digest == ARCHIVED_BETA24:
                end, residual = 873, "9.8751706e-11"
            else:
                end, residual = 874, "9.7311389e-11"
                inspect_sectors(page, width)
                inspect_studies(page, width)
                if digest != ARCHIVED_BETA25:
                    end, residual = 875, "9.5527854e-11"
                    inspect_progression(page, width)
                    if digest != ARCHIVED_BETA26:
                        end, residual = 876, "9.8470937e-11"
                        inspect_refinement(page, width)
                        if digest != ARCHIVED_BETA27:
                            current = digest != ARCHIVED_BETA28
                            inspect_cycles(page, width, current=current)
                            if current:
                                end, residual = 878, "9.1162297e-11"
                                if digest != ARCHIVED_BETA29:
                                    end, residual = 880, "9.6019247e-11"
                                    if digest != ARCHIVED_BETA210:
                                        end, residual = 881, "8.9226132e-11"
                                        inspect_micro(page, width)
                                        if digest != ARCHIVED_BETA211:
                                            end, residual = 882, "9.4646514e-11"
                                            inspect_partition(page, width)
                                            if digest != ARCHIVED_BETA212:
                                                end, residual = 883, "9.7317109e-11"
                                                inspect_work(page, width)
                                                assert (
                                                    "8.2729949e-11"
                                                    in page.inner_text("#jointRows")
                                                )
                                    inspect_independent(page, width, end)
            if not old:
                inspect_boundary(page, width)
            assert f"増分 {end}" in page.locator("#continuous").inner_text()
            assert residual in page.locator("#continuous").inner_text()
            assert (
                f"増分 {end if end >= 878 else end + 1}"
                in page.locator(
                    "#futureProof" if end >= 877 else "#nextProof"
                ).inner_text()
            )
            assert page.locator("#proofStep").input_value() == str(end)
            assert page.locator("#proofStep option").count() == end - 857
            for step in range(858, end + 1):
                page.locator("#proofStep").select_option(str(step))
                numbers = page.locator("#proofRows td").all_text_contents()
                assert len(numbers) == 10
                for i in (0, 1):
                    a, b, total, rate, error = map(float, numbers[i::2])
                    assert (
                        abs(a + b - total) < 1e-18
                        and 0 < total < 1e-10
                        and 0 <= rate < 1
                        and 0 < error < 1000
                    )
            if width >= 1000:
                rows = download(page, "#proofCSV")
                assert len(rows) == 1 + 2 * (end - 857)
                for j, row in enumerate(rows[1:]):
                    assert row[:2] == [str(858 + j // 2), ("plus", "minus")[j % 2]]
                    a, b, total, rate, error = map(int, row[2:])
                    assert a + b == total < 10**8 and 0 <= rate < 10**9 and error > 0
        assert page.locator("#gridEnds tr").count() == 4
        assert page.locator("#gridF").input_value() == "1.3"
        assert "0.83516%" in page.locator("#gridDifferences").inner_text()
        assert page.locator("#gridF option").count() == 19
        for i in range(19):
            page.locator("#gridF").select_option(index=i)
            assert "未到達" not in page.locator("#gridDifferences").inner_text()
            assert page.locator("#gridDifferences tr").count() == 3
        assert "0.29539%" in page.locator("#gridDifferences").inner_text()
        assert page.locator("body").evaluate("b=>b.scrollWidth<=window.innerWidth")
        if width >= 1000:
            comparison = download(page, "#nestedCSV")
            assert len(comparison) == 1 + 3 * 19 and comparison[19][:3] == [
                "1",
                "2",
                "1.3",
            ]
            for row in comparison[1:]:
                assert 1 < float(row[2]) <= min(map(float, row[-2:])) <= 1.3
                assert all(float(x) >= 0 for x in row[3:5]) and 0 <= int(row[5]) < 661
    assert "63.41095" in page.locator("#runs").inner_text()
    assert "67.57965" in page.locator("#runs").inner_text()
    assert "1.2310546875" in page.locator("#stageTrials").inner_text()
    assert page.locator("#pairs tr").count() == 3
    page.locator("#factor").select_option(index=2)
    assert "0.012417%" in page.locator("#pairs tr.chosen").inner_text()
    assert "1.336972921581" in page.locator("#startStrength").inner_text()
    assert page.locator("#ends tr td:nth-child(2)").all_inner_texts() == ["87", "95"]
    if width >= 1000:
        rows = download(page, "#strengthCSV")
        assert len(rows) == 1 + 60 + 63 + 74 + 77 + 87 + 95
        assert all(float(row[-1]) < 1e-9 for row in rows[1:])
        assert rows[-1][:6] == ["1.3375", "16", "79", "95", "100", "1.3375"]
    page.close()
    print(f"Offline validation {width}px OK", flush=True)


def inspect_boundary(page, width):
    rows = page.locator("#boundaryRows tr")
    assert rows.count() == 12
    pick = page.locator("#boundaryPick")
    assert pick.input_value() == "grid134"
    assert "100.0000000%" in page.locator("#boundaryRead").inner_text()
    for i in range(12):
        pick.select_option(index=i)
        count = int(rows.nth(i).locator("td").nth(2).inner_text())
        assert page.locator("#boundaryRows .chosen").count() == 1
        assert page.locator("#boundaryGraph circle").count() == count + 1
        assert page.locator("#boundaryRange").input_value() == str(count)
    page.locator("#boundaryRange").press("Home")
    assert "増分 1 /" in page.locator("#boundaryRead").inner_text()
    pick.select_option("limit135")
    assert "99.9481829%" in page.locator("#boundaryRead").inner_text()
    assert "1.35502%" in page.locator("#boundaryNote").inner_text()
    assert "途中まで" in rows.all_inner_texts()[-1]
    expected = {}
    for row in rows.all():
        f, n, count, progress, verdict = row.locator("td").all_text_contents()
        label = f.split()
        key = (
            float(label[0]),
            1 / int(n.split("/")[-1]),
            label[1] if len(label) == 2 else "",
        )
        assert key not in expected
        assert (progress == "100%") == (verdict == "全自重")
        expected[key] = int(count), int(verdict == "全自重")
    if width < 1000:
        return
    table = download(page, "#boundaryCSV")
    assert len(table) == 1 + sum(size for size, _ in expected.values())
    seen = {key: 0 for key in expected}
    for row in table[1:]:
        marker = {"grid134": "A", "alt134": "B", "another135": "A", "test135": "B"}.get(
            row[11], ""
        )
        key = float(row[0]), float(row[1]), marker
        size, complete = expected[key]
        idx = int(row[2])
        seen[key] += 1
        assert idx == seen[key] <= size and int(row[7]) == complete
        assert 0 < float(row[3]) <= 1 and (float(row[3]) == 1) == (
            idx == size and bool(complete)
        )
        assert 0 <= float(row[5]) < 1e-9 and 0 <= float(row[6]) < 1e-9
        if (
            complete
            and (key[1] == 1 / 64 or row[11] == "alt134")
            and idx == size
            and key[0] < 1.35
        ):
            assert float(row[8]) >= 0 and float(row[9]) >= 0 and 0 <= int(row[10]) < 661
        else:
            assert row[8:11] == ["", "", ""]
