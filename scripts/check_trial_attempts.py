"""Check the offline attempt viewer against solver logs, point by point."""

import json
import re
from collections import Counter

if __package__:
    from .check_trial_strain import download
    from .check_trial_strain import read as read_csv
else:
    from check_trial_strain import download
    from check_trial_strain import read as read_csv


def read(folder):
    (raw,) = re.findall(
        r"^const \[samples,names\]=(.+);$",
        (folder / "attempts.html").read_text(encoding="utf8"),
        re.MULTILINE,
    )
    return json.loads(raw)[0]


def compare_counts(samples, records):
    totals = Counter()
    for s, r in zip(samples, records, strict=True):
        assert s["id"] == r["id"] and s["title"] == r["title"]
        accepted = rejected = 0
        for f, g in zip(s["frames"], r["stages"], strict=True):
            assert f["name"] == g["name"]
            totals["stages"] += 1
            end = 0
            for item in g["attempts"]:
                assert item["from"] == end < item["to"] <= 1
                if item["accepted"]:
                    end = item["to"]
                    accepted += 1
                else:
                    rejected += 1
            assert end == 1
        assert (s["accepted"], s["rejected"]) == (accepted, rejected)
        totals.update(accepted=accepted, rejected=rejected)
    assert totals == {"stages": 29, "accepted": 554, "rejected": 516}


def verify_result(folder, row, result):
    (sample,) = (s for s in read(folder) if s["id"] == row["id"])
    groups = sample["stages"]
    assert len(groups) == len(result["frames"]) and result["geostatic"]["complete"]
    for initial, stages, log in (
        (True, groups[:1], result["geostatic"]["attempts"]),
        (False, groups[1:], result["attempts"]),
    ):
        entries = [
            (stage["name"], item) for stage in stages for item in stage["attempts"]
        ]
        for i, ((name, r), x) in enumerate(zip(entries, log, strict=True)):
            assert x["stage"] == ("geostatic_equilibration" if initial else name)
            assert r["index"] == i and r["reason"] == x["reason"]
            assert r["from"] == x["progress_from"] and r["to"] == x["progress_to"]
            assert (
                r["accepted"] is x["accepted"]
                and x["committed_state_unchanged_on_rejection"] is not r["accepted"]
            )
            assert (
                r["iterations"] == x["newton_iterations"]
                and r["residual"] == x["relative_force_residual"]
            )
            if not r["accepted"]:
                assert (
                    x["stage"] == log[i + 1]["stage"]
                    and log[i + 1]["progress_from"] == r["from"]
                )
            p = r["path"]
            a = x.get("joint_path_error")
            if a is None:
                assert p is None and sample["id"] != "WetRefined"
                continue
            assert sample["id"] == "WetRefined" and p is not None
            assert len(a["slip_errors_m"]) == len(a["dissipation_errors_kpa_m"]) == 32
            assert p["slip_m"] == max(abs(v) for xyz in a["slip_errors_m"] for v in xyz)
            assert p["dissipation_kpa_m"] == max(
                map(abs, a["dissipation_errors_kpa_m"])
            )
            assert p["slip_budget_m"] == a["slip_budget_m"]
            assert p["dissipation_budget_kpa_m"] == a["dissipation_budget_kpa_m"]
            over = any(
                abs(v) > p["slip_budget_m"] for xyz in a["slip_errors_m"] for v in xyz
            ) or any(
                abs(v) > p["dissipation_budget_kpa_m"]
                for v in a["dissipation_errors_kpa_m"]
            )
            assert p["over_budget"] is over
            assert (
                p["hidden"] == a["hidden_midpoint_switch_points"]
                and p["disagreement"] == a["endpoint_disagreement_points"]
            )
            e = a.get("friction_event_target")
            assert p["event"] == e and r["accepted"] is (not over and e is None)
            assert p["event_states"] == (
                [a[k + "_status"][e[1]] for k in ("old", "midpoint", "coarse", "fine")]
                if e
                else None
            )
            assert p["retry"] == (None if r["accepted"] else log[i + 1]["progress_to"])


def code(r):
    if r["accepted"]:
        return "ok"
    p = r["path"]
    if p is None:
        return "test"
    if p["event"] is None:
        return "limit"
    return "both" if p["over_budget"] else "event"


def check_csv(row, s, i, j):
    g = s["stages"][i]
    r = g["attempts"][j]
    assert len(row) == 29 and None not in row and None not in row.values()
    assert (
        row["sample"],
        int(row["stage_index"]),
        row["stage"],
        int(row["attempt"]),
    ) == (s["id"], i, g["name"], j + 1)
    assert (
        float(row["progress_from"]) == r["from"]
        and float(row["progress_to"]) == r["to"]
    )
    assert float(row["committed_to"]) == (r["to"] if r["accepted"] else r["from"])
    assert int(row["accepted"]) == r["accepted"] and row["decision"] == code(r)
    assert (
        row["reason"] == r["reason"]
        and int(row["newton_iterations"]) == r["iterations"]
    )
    assert float(row["relative_force_residual"]) == r["residual"]
    if r["accepted"]:
        assert not row["next_retry_to"]
    else:
        assert float(row["next_retry_to"]) == g["attempts"][j + 1]["to"]
    p = r["path"]
    if p is None:
        assert not any(list(row.values())[13:])
        return
    for k in ("slip", "dissipation"):
        suffix = "_m" if k == "slip" else "_kpa_m"
        val, limit = k + suffix, k + "_budget" + suffix
        assert float(row[val]) == p[val] and float(row[limit]) == p[limit]
        assert float(row[k + "_ratio"]) == p[val] / p[limit]
    assert (
        int(row["hidden_switches"]) == p["hidden"]
        and int(row["endpoint_disagreement"]) == p["disagreement"]
    )
    assert int(row["over_budget"]) == p["over_budget"]
    states = [row["event_" + k] for k in ("old", "midpoint", "coarse", "fine")]
    if p["event"]:
        t, point = p["event"]
        assert int(row["point"]) == point and float(row["friction_target"]) == t
        assert (
            int(row["before_event"]) == (p["retry"] < t) and states == p["event_states"]
        )
    else:
        assert not any(
            [*states, row["friction_target"], row["point"], row["before_event"]]
        )


def compare_pair(page, data):
    positions = [(i, j) for i in range(7) for j in (2, 3)]
    for (i, j), r in zip(positions, download(page, "#pairCsv"), strict=True):
        g = data[j]["stages"][i]
        a = g["attempts"]
        c = Counter(map(code, a))
        assert (
            r["sample"] == data[j]["id"]
            and r["stage"] == g["name"]
            and int(r["stage_index"]) == i
        )
        assert (
            int(r["attempts"]) == len(a)
            and int(r["accepted"]) == c["ok"]
            and int(r["rejected"]) == len(a) - c["ok"]
        )
        assert [
            int(r[k]) for k in ("injected", "event_only", "budget_only", "both")
        ] == [c[k] for k in ("test", "event", "limit", "both")]
        assert int(r["newton_iterations"]) == sum(v["iterations"] for v in a)
        assert int(r["before_event"]) == sum(
            1
            for v in a
            if (p := v["path"]) and p["event"] and p["retry"] < p["event"][0]
        )


def inspect(home, folder, width):
    data = read(folder)
    with home.expect_popup() as event:
        home.click("#attemptsLink")
    page = event.value
    base = (folder / "attempts.html").as_uri()
    page.set_viewport_size({"width": width, "height": 900})
    page.wait_for_selector("#groups button")
    assert page.url == home.locator("#attemptsLink").evaluate("a=>a.href")
    grouped = (folder / "retries.html").is_file()
    mapped = (folder / "events.html").is_file()
    combined = download(page, "#allCsv")
    assert len(combined) == 1070
    numbers = Counter()
    n = 0
    for sample, s in enumerate(data):
        page.select_option("#sample", str(sample))
        assert page.locator("#groups button").count() == len(s["stages"])
        assert page.is_visible("#pair") == (sample in (2, 3))
        for i, g in enumerate(s["stages"]):
            page.select_option("#stage", str(i))
            a = g["attempts"]
            assert int(page.inner_text("#tried")) == len(a)
            assert int(page.inner_text("#accepted")) == sum(v["accepted"] for v in a)
            assert int(page.inner_text("#rejected")) == sum(
                not v["accepted"] for v in a
            )
            assert (
                page.locator("#home").get_attribute("href")
                == f"index.html#stage/{s['id']}/{i}"
            )
            raw, views, overflow = page.evaluate("""async()=>{
                const el=id=>document.getElementById(id);
                const input=el("position"),rows=[];
                const csv=await (await fetch(el("csv").href)).text();
                for(let j=1;j<=+input.max;j++){
                  input.value=j;input.dispatchEvent(new Event('input'));
                  rows.push([location.hash,el("kind").textContent,el("retry").hidden,el("pathData").hidden,
                  el("pathData").hidden||el("eventInfo").hidden?null:el("joint").getAttribute("href"),
                  +el("rows").querySelector(".selected button").textContent,
                  el("groupLink")?.getAttribute("href")??null,
                  el("pathData").hidden||el("eventInfo").hidden?null:el("eventMap")?.getAttribute("href")??null]);
                }
                return [csv,rows,document.documentElement.scrollWidth>innerWidth];
            }""")
            assert not overflow
            for j, (r, view, export) in enumerate(
                zip(a, views, read_csv(raw), strict=True)
            ):
                assert export == combined[n]
                check_csv(export, s, i, j)
                label, decision, accepted, nonpath, link, active, group, event_map = (
                    view
                )
                assert group == (
                    f"retries.html#{s['id']}/{i}/{j}/all" if grouped else None
                )
                assert event_map == (
                    f"events.html#trial/{i}/{j}"
                    if mapped and r["path"] and r["path"]["event"]
                    else None
                )
                assert label == f"#{s['id']}/{i}/{j}/all/0" and active == j + 1
                assert accepted == r["accepted"] and nonpath == (r["path"] is None)
                assert (
                    decision
                    == {
                        "ok": "受理",
                        "test": "検証用の棄却",
                        "both": "棄却 · 摩擦状態の変化と許容値超過",
                        "event": "棄却 · 摩擦状態の変化のみ",
                        "limit": "棄却 · 許容値超過のみ",
                    }[code(r)]
                )
                if r["path"] and r["path"]["event"]:
                    gp = r["path"]["event"][1]
                    assert (
                        link
                        == f"joint.html#WetRefined/{i}/WetRefined/{max(0, i - 1)}/{gp}/status/to/all"
                    )
                else:
                    assert link is None
                numbers[code(r)] += 1
                n += 1
    assert numbers == {
        "ok": 554,
        "test": 8,
        "event": 208,
        "limit": 1,
        "both": 299,
    } and n == len(combined)
    page.click("#example")
    assert (
        page.url.endswith("#WetRefined/5/80/early/1")
        and page.locator("#position").get_attribute("max") == "40"
    )
    assert page.is_visible("#eventInfo") and page.input_value("#filter") == "early"
    compare_pair(page, data)
    page.click("#next")
    page.click("#prev")
    page.click("#zoom")
    page.reload()
    assert page.input_value("#filter") == "early" and page.url.endswith("/5/80/early/0")
    page.click("#retry")
    assert page.url.split("#")[-1].split("/")[:3] == ["WetRefined", "5", "81"]
    page.click('#reasons [data-key="limit"]')
    assert (
        page.is_disabled("#next")
        and page.is_disabled("#prev")
        and not page.is_visible("#eventInfo")
    )
    page.click("#clear")
    page.locator("#peerRows button").first.click()
    assert page.url.endswith("#WetCycle/5/0/all/0")
    page.locator("#groups button").nth(2).click()
    page.click('#reasons [data-key="test"]')
    assert page.is_visible("#retry")
    page.click("#retry")
    assert page.input_value("#filter") == "all"
    page.click("#example")
    page.click("#joint")
    page.wait_for_selector("#point")
    assert page.input_value("#point") == "11"
    for invalid in (
        "WetCycle/9/0/all/0",
        "WetRefined/5/80/ok/1",
        "Column/0/0/constructor/0",
        "Column/0/0/all/0/0",
        "bad/0/0/all/0",
        "WetRefined/5/-1/ok/1",
    ):
        page.goto(base + "#" + invalid)
        page.wait_for_function("document.getElementById('sample')?.value==='0'")
        assert (
            page.input_value("#stage") == "0" and page.input_value("#filter") == "all"
        )
    page.click("#example")
    page.click("#stageEnd")
    page.wait_for_selector("#attemptsLink")
    assert (
        page.locator("#attemptsLink").get_attribute("href")
        == "attempts.html#WetRefined/5/0/all/0"
    )
    page.close()
    print(
        width,
        "verified 1070 attempts, 29 stage exports, 507 event links, 14 pair summaries and retry filters",
        flush=True,
    )
