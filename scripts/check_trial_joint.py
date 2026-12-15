"""Check the offline joint maps, weighted transitions and exports against the reports."""

import csv
import io
import math

if __package__:
    from .trial_joint import FIELDS, STATUS, catalog
else:
    from trial_joint import FIELDS, STATUS, catalog

COLUMNS = (*FIELDS, *(s + "_pct" for s in STATUS))
UNITS = {k: k + ("_mm" if k in ("opening", "gap", "slip") else "_kpa") for k in FIELDS}


def equal(a, b):
    assert math.isclose(float(a), b, abs_tol=2e-11, rel_tol=2e-13), (a, b)


def vector(a, b):
    for left, right in zip(a, b, strict=True):
        equal(left, right)


def rows(page, button):
    with page.expect_download() as result:
        page.click("#" + button)
    assert result.value.suggested_filename.startswith("SolidCraft-contact-")
    return list(csv.DictReader(io.StringIO(result.value.path().read_bytes().decode())))


def means(case, i):
    weights = [p["weight"] for p in case["points"]]
    area = math.fsum(weights)
    items = case["frames"][i]["values"]

    def average(fn):
        return math.fsum(w * fn(v) for w, v in zip(weights, items, strict=True)) / area

    result = {k: average(lambda v, k=k: v[k]) for k in FIELDS}
    for state in STATUS:
        result[state + "_pct"] = 100 * average(lambda v, s=state: v["status"] == s)
    return result


def partition(points, left, right):
    cells = []
    for a in STATUS:
        for b in STATUS:
            weights = [
                p["weight"]
                for p, x, y in zip(points, left, right, strict=True)
                if x["status"] == a and y["status"] == b
            ]
            cells.extend((len(weights), math.fsum(weights)))
    return cells


def check_csv(page, base, i, target, j, spot):
    a, b = base["frames"][i], target["frames"][j]
    points = target["points"]
    assert points == base["points"]

    def check_pair(row):
        assert [row["from_case"], row["from_stage"], int(row["from_index"])] == [
            base["id"],
            a["name"],
            i,
        ]
        assert [row["to_case"], row["to_stage"], int(row["to_index"])] == [
            target["id"],
            b["name"],
            j,
        ]

    def check_point(row, p):
        q = points[p]
        assert int(row["point"]) == p and int(row["face"]) == q["face"]
        vector(
            [row[k] for k in ("x_m", "y_m", "z_m", "weight_m2")],
            [*q["xyz"], q["weight"]],
        )

    values = rows(page, "export")
    assert len(values) == len(points)
    for n, row in enumerate(values):
        check_pair(row)
        check_point(row, n)
        x, y = a["values"][n], b["values"][n]
        assert (row["from_status"], row["to_status"]) == (x["status"], y["status"])
        for k in FIELDS:
            vector(
                [row[p + UNITS[k]] for p in ("from_", "to_", "diff_")],
                [x[k], y[k], y[k] - x[k]],
            )
    history = rows(page, "historyCsv")
    assert len(history) == len(target["frames"])
    for n, row in enumerate(history):
        check_point(row, spot)
        frame = target["frames"][n]
        v = frame["values"][spot]
        assert row["sample"] == target["id"] and int(row["stage_index"]) == n
        assert row["stage"] == frame["name"] and row["status"] == v["status"]
        vector([row[UNITS[k]] for k in FIELDS], [v[k] for k in FIELDS])
    summary = rows(page, "summaryCsv")
    assert len(summary) == 20
    for row in summary:
        check_pair(row)
    l, r = means(base, i), means(target, j)
    for k, row in zip(COLUMNS, summary[:11], strict=True):
        assert row["metric"] == UNITS.get(k, k)
        vector([row[n] for n in ("from", "to", "diff")], [l[k], r[k], r[k] - l[k]])
    states = partition(points, a["values"], b["values"])
    for n, row in enumerate(summary[11:]):
        assert row["metric"] == STATUS[n // 3] + "_to_" + STATUS[n % 3]
        count, area = states[2 * n : 2 * n + 2]
        assert int(row["points"]) == count
        vector([row["area_m2"], row["area_pct"]], [area, 100 * area])


def all_pairs(page, data):
    count = total = 0
    for t, case in enumerate(data):
        frames = case["frames"]
        page.select_option("#sample", str(t))
        for j, frame in enumerate(frames):
            result = page.evaluate(
                """j=>{
              const el=id=>document.getElementById(id);
              const choose=(id,v)=>{el(id).value=v;el(id).dispatchEvent(new Event("change"))};
              const table=id=>Array.from(el(id).querySelectorAll('tbody td[title]'),x=>Number(x.title));
              const cloud=()=>Array.from(el("points").children,x=>x.dataset.value);
              const out=[];
              choose("stage",j);
              for(const opt of Array.from(el("from").options)){
                choose("from",opt.value);
                choose("field","pressure");choose("mode","diff");
                const shown=cloud().map(Number);
                const matrix=Array.from(el("matrix").querySelectorAll("td"),x=>[+x.dataset.count,+x.dataset.area]).flat();
                out.push([opt.value,table("averages"),matrix,shown,Number(el("point").value),table("values")]);
              }
              if(document.documentElement.scrollWidth>innerWidth)throw Error("overflow");
              return out;
            }""",
                j,
            )
            assert len(result) == len(frames) + int(t < 2)
            for option, summary, matrix, pressures, p, values in result:
                base, i = (data[1 - t], j) if option == "peer" else (case, int(option))
                points = case["points"]
                left = base["frames"][i]["values"]
                right = frame["values"]
                a, b = means(base, i), means(case, j)
                vector(summary, [v for k in COLUMNS for v in (a[k], b[k], b[k] - a[k])])
                vector(matrix, partition(points, left, right))
                vector(
                    pressures,
                    [
                        y["pressure"] - x["pressure"]
                        for x, y in zip(left, right, strict=True)
                    ],
                )
                x, y = left[p], right[p]
                vector(values, [v for k in FIELDS for v in (x[k], y[k], y[k] - x[k])])
                count += 1
                total += len(points)
    assert (count, total) == (193, 73568)


def inspect(home, folder, width):
    data = catalog(folder)
    root = (folder / "index.html").as_uri()
    for i in range(5):
        home.locator("#samples button").nth(i).click()
        assert home.locator("#jointLink").is_visible() == (i >= 2)
    home.goto(root + "#stage/WetRefined/3")
    home.wait_for_function(
        "document.getElementById('jointLink').href.includes('#WetRefined/3/')"
    )
    with home.expect_popup() as popup:
        home.click("#jointLink")
    page = popup.value
    page.set_viewport_size({"width": width, "height": 915})
    page.wait_for_selector("#points circle")
    assert page.url.endswith("#WetRefined/3/WetCycle/3/0/status/to/all")
    page.click("#compareSlip")
    assert page.input_value("#mode") == "diff"
    page.click("#peak")
    p = max(
        range(32),
        key=lambda n: abs(
            data[1]["frames"][3]["values"][n]["slip"]
            - data[0]["frames"][3]["values"][n]["slip"]
        ),
    )
    assert int(page.input_value("#point")) == p
    check_csv(page, data[0], 3, data[1], 3, p)
    page.click("#swap")
    assert page.input_value("#sample") == "0"
    page.locator("#points circle").nth(4).click()
    assert page.input_value("#point") == "4"
    check_csv(page, data[1], 3, data[0], 3, 4)
    page.click("#compareFlow")
    assert (
        page.input_value("#field") == "water"
        and page.locator("#from option").count() == 9
    )
    check_csv(page, data[2], 1, data[2], 3, 0)
    page.click("#compareReset")
    ids = [
        i for i, v in enumerate(data[2]["frames"][8]["values"]) if v["status"] == "slip"
    ]
    assert len(ids) == 20
    page.click('#matrix button[data-key="slip-slip"]')
    assert page.locator('#points circle[opacity="1"]').count() == 20
    for i in ids:
        assert int(page.input_value("#point")) == i
        page.evaluate("document.getElementById('next').click()")
    assert page.url.endswith(
        f"#SeepageReset/8/SeepageReset/7/{ids[0]}/status/to/slip-slip"
    )
    page.reload()
    assert page.locator('#points circle[opacity="1"]').count() == 20
    assert page.get_attribute("#seam", "href") == "seam.html#SeepageReset/8/4/z/total"
    assert page.get_attribute("#detail", "href") == "SeepageReset/report.html?step=8"
    check_csv(page, data[2], 7, data[2], 8, ids[0])
    page.click("#clear")
    assert page.locator('#points circle[opacity="1"]').count() == 864
    for key in FIELDS:
        page.select_option("#field", key)
        for mode in ("from", "to", "diff"):
            page.select_option("#mode", mode)
            cloud = page.eval_on_selector_all(
                "#points circle", "dots=>dots.map(d=>Number(d.dataset.value))"
            )
            a, b = [f["values"] for f in data[2]["frames"][7:]]
            vector(
                cloud,
                [
                    {"from": x[key], "to": y[key], "diff": y[key] - x[key]}[mode]
                    for x, y in zip(a, b, strict=True)
                ],
            )
        series = page.eval_on_selector_all(
            "#timeline button", "rows=>rows.map(r=>Number(r.dataset.value))"
        )
        vector(series, [f["values"][ids[0]][key] for f in data[2]["frames"]])
    page.locator("#timeline button").nth(3).click()
    assert page.input_value("#stage") == "3"
    page.goto(
        (folder / "joint.html").as_uri() + "#SeepageReset/8/WetCycle/3/4/status/to/all"
    )
    page.wait_for_function("location.hash==='#WetRefined/3/WetCycle/3/0/slip/diff/all'")
    all_pairs(page, data)
    page.goto((folder / "seam.html").as_uri() + "#SeepageReset/8/30/z/total")
    assert (
        page.get_attribute("#joint", "href")
        == "joint.html#SeepageReset/8/SeepageReset/7/0/status/to/all"
    )
    page.close()
    home.goto(root)
    home.reload()
    print(
        width,
        "193 joint comparisons, 73568 point pairs, weighted transitions, CSV and bookmarks OK",
        flush=True,
    )
