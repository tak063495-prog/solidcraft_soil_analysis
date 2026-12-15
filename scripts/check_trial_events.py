"""Exercise the 04 retry map offline."""

from collections import Counter
from fractions import Fraction
from math import isclose

if __package__:
    from . import trial_joint
    from .check_trial_attempts import read
    from .check_trial_strain import download
else:
    import trial_joint
    from check_trial_attempts import read
    from check_trial_strain import download


def check_exports(page, folder):
    stages = read(folder)[3]["stages"]
    points = trial_joint.case(folder, "WetRefined")["points"]
    rows = download(page, "#csv")
    assert len(rows) == 507
    wanted = []
    for i, stage in enumerate(stages):
        for j, a in enumerate(stage["attempts"]):
            if a["accepted"]:
                continue
            if a["path"]["event"] is None:
                assert (
                    page.get_attribute("#other", "href")
                    == f"attempts.html#WetRefined/{i}/{j}/all/1"
                )
            else:
                wanted.append((i, j, a))
    bins = Counter()
    counts = Counter()
    for row, (i, j, a) in zip(rows, wanted, strict=True):
        p = a["path"]
        t, n = p["event"]
        geom = points[n]
        k = int(row["bin_start_percent"])
        assert len(row) == 19 and k % 10 == 0 and k <= 100 * Fraction(t) < k + 10
        assert row["stage"] == stages[i]["name"]
        assert tuple(
            int(row[key]) for key in ("stage_index", "attempt", "point", "face")
        ) == (i, j + 1, n, geom["face"])
        assert [float(row[axis + "_m"]) for axis in "xyz"] == geom["xyz"]
        assert [
            float(row[key])
            for key in ("progress_from", "progress_to", "friction_target", "retry_to")
        ] == [a["from"], a["to"], t, p["retry"]]
        assert [row[key] for key in ("old", "midpoint", "coarse", "fine")] == p[
            "event_states"
        ]
        assert int(row["before_event"]) == (p["retry"] < t)
        assert int(row["over_budget"]) == p["over_budget"]
        bins[k // 10] += 1
        counts[n] += 1
    assert page.locator("#hist button").evaluate_all(
        "bs=>bs.map(b=>+b.firstChild.data)"
    ) == [bins[i] for i in range(10)]
    dots = page.locator("#map [data-point]").evaluate_all(
        "bs=>bs.map(b=>[+b.dataset.point,+b.getAttribute('cx'),+b.getAttribute('cy')])"
    )
    assert len(dots) == 32
    for n, (i, x, y) in enumerate(dots):
        u, v, _ = points[n]["xyz"]
        assert n == i and isclose((x - 45) / 371, u) and isclose((390 - y) / 371, v)
    exported = download(page, "#pointCsv")
    assert len(exported) == 32
    for n, r in enumerate(exported):
        assert int(r["point"]) == n and int(r["events"]) == counts[n]
        assert int(r["face"]) == points[n]["face"]
        assert [float(r[k + "_m"]) for k in "xyz"] == points[n]["xyz"]
        assert int(r["event_only"]) + int(r["both"]) == counts[n]
    assert [
        sum(int(r[k]) for r in exported) for k in ("event_only", "both", "before_event")
    ] == [208, 299, 79]
    return rows, exported


def inspect(home, folder, width):
    with home.expect_popup() as event:
        home.click("#eventLink")
    page = event.value
    page.set_viewport_size({"width": width, "height": 900})
    page.wait_for_selector("#hist button")
    assert page.url == (folder / "events.html").as_uri()
    assert page.evaluate("document.documentElement.scrollWidth") <= width
    rows, points = check_exports(page, folder)
    for i, n in enumerate((0, 33, 129, 87, 0, 173, 85)):
        page.select_option("#stage", str(i))
        assert page.is_visible("#empty") == (n == 0)
        assert page.is_visible("#detail") == (n > 0)
        assert page.is_disabled("#hot") == (n == 0)
        assert len(download(page, "#csv")) == n
    page.click("#clear")
    page.click("#hot")
    assert page.input_value("#point") == "3"
    assert download(page, "#pointCsv") == points
    assert download(page, "#csv") == [r for r in rows if r["point"] == "3"]
    page.click("#peak")
    k = page.input_value("#bin")
    page.click(f'#hist button[data-bin="{k}"]')
    assert page.input_value("#bin") == "-1"
    page.click('#map [data-point="3"]')
    assert page.input_value("#point") == "-1"
    for kind, n in (("event", 208), ("both", 299)):
        page.select_option("#kind", kind)
        assert len(download(page, "#csv")) == n
    page.click("#example")
    assert download(page, "#csv") == [r for r in rows if int(r["before_event"])]
    page.click('#points [data-point="18"]')
    assert len(download(page, "#csv")) == 11
    page.click("#next")
    bookmark = page.url
    assert "2 / 11" in page.inner_text("#counter")
    page.click("#prev")
    page.goto(bookmark)
    page.wait_for_function(
        "document.querySelector('#counter').textContent.startsWith('2 / 11')"
    )
    page.click("#clear")
    pos = next(
        i
        for i, r in enumerate(rows, 1)
        if r["stage_index"] == "5" and r["attempt"] == "81"
    )
    page.locator("#slider").evaluate(
        "(el,i)=>{el.value=i;el.dispatchEvent(new Event('input'))}", pos
    )
    assert "81 回目" in page.inner_text("#current")
    assert page.get_attribute("#home", "href") == "index.html#stage/WetRefined/5"
    page.click("#attempt")
    page.wait_for_selector("#eventMap")
    assert page.url.endswith("attempts.html#WetRefined/5/80/all/1")
    page.click("#eventMap")
    page.wait_for_selector("#map circle")
    assert page.url.endswith("events.html#trial/5/80")
    assert page.input_value("#stage") == "5" and page.input_value("#point") == "11"
    assert "81 回目" in page.inner_text("#current")
    page.click("#joint")
    page.wait_for_selector("#point")
    assert page.input_value("#point") == "11"
    page.close()
    print(
        width,
        "verified 507 retry targets, 32 contact points, 10 bins, exports and links",
        flush=True,
    )
