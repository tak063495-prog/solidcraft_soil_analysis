"""Verify the accepted intervals and the individual attempts behind each one."""

from collections import Counter

if __package__:
    from .check_trial_attempts import read
    from .check_trial_strain import download
else:
    from check_trial_attempts import read
    from check_trial_strain import download


def expected(samples):
    """Rebuild groups from the solver attempt sequence, using acceptance markers."""
    for s in samples:
        for i, g in enumerate(s["stages"]):
            start = 0
            count = 0
            for j, r in enumerate(g["attempts"]):
                if not r["accepted"]:
                    continue
                count += 1
                entries = g["attempts"][start : j + 1]
                yield s["id"], i, g["name"], count, start, entries
                start = j + 1
            assert start == len(g["attempts"])


def check_group(row, record):
    name, i, stage, n, first, attempts = record
    a, b = attempts[0], attempts[-1]
    assert len(row) == 24 and None not in row and None not in row.values()
    assert row["sample"] == name and row["stage"] == stage
    assert tuple(
        int(row[k])
        for k in (
            "stage_index",
            "group",
            "first_attempt",
            "accepted_attempt",
            "rejections",
        )
    ) == (i, n, first + 1, first + len(attempts), len(attempts) - 1)
    assert all(r["from"] == a["from"] for r in attempts)
    assert [
        float(row[k])
        for k in ("progress_from", "first_to", "accepted_to", "width_ratio")
    ] == [a["from"], a["to"], b["to"], (b["to"] - b["from"]) / (a["to"] - a["from"])]
    assert int(row["iterations"]) == sum(r["iterations"] for r in attempts)
    assert int(row["rejected_iterations"]) == sum(
        r["iterations"] for r in attempts[:-1]
    )
    assert int(row["accepted_iterations"]) == b["iterations"]
    for prefix, r in (("first", a), ("accepted", b)):
        assert float(row[prefix + "_residual"]) == r["residual"]
        p = r["path"]
        for label, field, limit in (
            ("slip", "slip_m", "slip_budget_m"),
            ("dissipation", "dissipation_kpa_m", "dissipation_budget_kpa_m"),
        ):
            value = row[f"{prefix}_{label}_ratio"]
            if p:
                assert float(value) == p[field] / p[limit]
            else:
                assert value == ""
    events = [r["path"] for r in attempts if r["path"] and r["path"]["event"]]
    points = [p["event"][1] for p in events]
    assert row["first_point"] == (str(points[0]) if points else "")
    assert row["last_point"] == (str(points[-1]) if points else "")
    assert int(row["point_changed"]) == (len(set(points)) > 1)
    assert int(row["before_event"]) == any(p["event"][0] > p["retry"] for p in events)


def check_rows(page, stage, sid, i):
    views, overflow = page.evaluate("""()=>{
        const seen=[];
        const link=id=>document.getElementById(id).getAttribute('href');
        for(let group=0;group<+document.getElementById("slider").max;group++){
            pos=group;step=0;show(false);
            let n=0;
            for(const b of document.querySelectorAll("#trials button")){
                step=n++;read(chosen[pos]);
                seen.push([link("attempt"),document.getElementById("map").hidden?null:link("map"),
                   b.classList.contains("ok"),b.lastChild.textContent,document.getElementById("errors").hidden,
                   document.getElementById("current").textContent]);
            }
        }
        return [seen,document.documentElement.scrollWidth>innerWidth]
    }""")
    assert not overflow
    for j, (r, view) in enumerate(zip(stage["attempts"], views, strict=True)):
        link, event, accepted, iterations, hidden, title = view
        assert link == f"attempts.html#{sid}/{i}/{j}/all/1"
        assert accepted == r["accepted"] and iterations == f"{r['iterations']} 回"
        assert title == f"試行 {j + 1}　" + ("受理" if accepted else "棄却")
        assert hidden == (r["path"] is None)
        if r["path"] and r["path"]["event"]:
            assert event == f"events.html#trial/{i}/{j}"
        else:
            assert event is None


def inspect(home, folder, width):
    data = read(folder)
    with home.expect_popup() as popup:
        home.click("#retryLink")
    page = popup.value
    page.set_viewport_size({"width": width, "height": 900})
    page.wait_for_selector("#trials button")
    assert page.url == home.locator("#retryLink").evaluate("a=>a.href")
    all_rows = download(page, "#allCsv")
    assert len(all_rows) == 554
    for row, record in zip(all_rows, expected(data), strict=True):
        check_group(row, record)
    assert Counter(int(r["rejections"]) for r in all_rows) == {
        0: 193,
        1: 222,
        2: 126,
        3: 10,
        4: 3,
    }
    assert sum(int(r["point_changed"]) for r in all_rows) == 56
    assert sum(int(r["before_event"]) for r in all_rows) == 73
    counts = Counter()
    for idx, s in enumerate(data):
        page.select_option("#sample", str(idx))
        for i, g in enumerate(s["stages"]):
            page.select_option("#stage", str(i))
            region = [
                row
                for row in all_rows
                if row["sample"] == s["id"] and int(row["stage_index"]) == i
            ]
            assert download(page, "#csv") == region
            assert (
                page.get_attribute("#home", "href") == f"index.html#stage/{s['id']}/{i}"
            )
            assert int(page.inner_text("#bars [aria-pressed=true] b")) == sum(
                r["iterations"] for r in g["attempts"]
            )
            counts.update(groups=len(region), attempts=len(g["attempts"]), stages=1)
            check_rows(page, g, s["id"], i)
    assert counts == {"groups": 554, "attempts": 1070, "stages": 29}
    page.click("#example")
    assert page.url.endswith("#WetRefined/5/92/four")
    assert page.inner_text("#sum") == "17 回" and page.inner_text("#rejects") == "4 回"
    assert len(download(page, "#csv")) == 2
    assert "点 18" in page.inner_text("#info")
    page.locator("#trials button").nth(1).click()
    assert "点 17" in page.inner_text("#info")
    page.click("#switch")
    assert page.url.endswith("#WetRefined/5/96/four") and not page.is_visible("#map")
    bookmark = page.url
    page.click("#next")
    assert "20 回" in page.inner_text("#sum")
    page.click("#prev")
    page.goto(bookmark)
    page.wait_for_function(
        "document.getElementById('current')?.textContent.includes('97　受理')"
    )
    page.select_option("#filter", "changed")
    assert all(int(r["point_changed"]) for r in download(page, "#csv"))
    page.click("#clear")
    page.click("#worst")
    assert page.inner_text("#sum") == "21 回"
    page.click('#bars button[data-sample="2"][data-stage="5"]')
    page.select_option("#filter", "retry")
    assert page.is_visible("#empty") and not page.is_visible("#selection")
    assert download(page, "#csv") == []
    assert page.url.endswith("#WetCycle/5/none/retry")
    page.reload()
    page.wait_for_selector("#empty")
    assert page.input_value("#stage") == "5" and page.input_value("#filter") == "retry"
    page.click("#clear")
    for invalid in (
        "WetRefined/5/none/all",
        "WetCycle/5/0/retry",
        "Column/0/0/constructor",
        "WetRefined/5/93/four/x",
        "WetRefined/5/-1/all",
        "WetRefined/5/999/all",
        "Column/3/0/all",
    ):
        page.click("#example")
        page.click("#next")
        assert "98" in page.inner_text("#current")
        page.goto((folder / "retries.html").as_uri() + "#" + invalid)
        page.wait_for_function(
            "document.getElementById('current')?.textContent.includes('93　棄却')"
        )
        assert (
            page.input_value("#filter") == "all" and page.input_value("#stage") == "5"
        )
    page.click("#clear")
    page.click("#example")
    page.click("#attempt")
    page.wait_for_selector("#groupLink")
    assert page.url.endswith("attempts.html#WetRefined/5/92/all/1")
    page.click("#groupLink")
    page.wait_for_selector("#trials button")
    assert page.url.endswith("retries.html#WetRefined/5/92/all")
    assert "93" in page.inner_text("#current")
    page.click("#map")
    page.wait_for_selector("#map circle")
    assert page.url.endswith("events.html#trial/5/92")
    assert page.input_value("#point") == "18"
    page.close()
    print(
        width,
        "verified 554 accepted intervals, 1070 trials, 29 stage exports, point and retry links",
        flush=True,
    )
