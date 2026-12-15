"""Offline verification of the depth plot, pair table, downloads and deep links."""

import csv
import io
import math

METRICS = ("loaded", "remaining", "rebound")
POINTS = ("mean", "0", "1", "2", "3")
LEVELS = ("surface", "interface", "bottom", "upper_layer", "lower_layer")


def quantities(row, metric, position):
    loaded, remaining = row["profile_mm"]

    def measure(i):
        indices = range(i, i + 4) if position == "mean" else [i + int(position)]

        def value(j):
            if metric == "loaded":
                return loaded[j]
            if metric == "remaining":
                return remaining[j]
            return loaded[j] - remaining[j]

        return math.fsum(value(j) for j in indices) / len(indices)

    top, mid, bottom = map(measure, [8, 4, 0])
    return (top, mid, bottom, top - mid, mid - bottom)


def verify_values(a, b, metric, p, actual):
    left = quantities(a, metric, p)
    right = quantities(b, metric, p)
    for x, y, values in zip(left, right, actual, strict=True):
        for u, v in zip((x, y, y - x), values, strict=True):
            assert math.isclose(u, float(v), abs_tol=1e-14, rel_tol=1e-13)


def verify_csv(raw, a, b):
    table = list(csv.DictReader(io.StringIO(raw)))
    assert len(table) == 75
    offset = 0
    for metric in METRICS:
        for position in POINTS:
            rows = table[offset : offset + 5]
            for level, r in zip(LEVELS, rows, strict=True):
                assert (
                    r["quantity"] == level
                    and r["metric"] == metric
                    and r["position"] == position
                )
                for item, key, kpa in (
                    (a, "base_case", "base_kpa"),
                    (b, "case", "kpa"),
                ):
                    assert (
                        r[key] == item[0] and float(r[kpa]) == item[1]["pressure_kpa"]
                    )
                assert (r["x_m"], r["y_m"]) == (
                    ("", "")
                    if position == "mean"
                    else (str(int(position) % 2), str(int(position) // 2))
                )
            verify_values(
                a[1],
                b[1],
                metric,
                position,
                [
                    [r[k] for k in ("base_mm", "target_mm", "difference_mm")]
                    for r in rows
                ],
            )
            offset += 5


def inspect(page, cases, width):
    catalog = [(key, row) for key, rows in cases.items() for row in rows]
    page.click("#profileGo")
    page.wait_for_selector("#profileTable td")
    # Bound browser transfer size to one set of 40 CSV tables at a time.
    query = """i=>{
      const out=[],keys=['Column','MccColumn'], pts=['mean','0','1','2','3'];
      const el=id=>document.getElementById(id);
      const csv=()=>decodeURIComponent(el("profileCsv").href.split(",")[1]);
      {
        el("baseCase").value=keys[Math.floor(i/20)];el("baseTick").value=1+i%20;
        for(let j=0;j<40;j++){
          const metric=['loaded','remaining','rebound'][(i+j)%3],p=pts[(i+2*j)%5];
          el("profilePoint").value=p;el("profileMetric").value=metric;
          select(keys[Math.floor(j/20)],1+j%20);
          const values=Array.from(el("profileTable").tBodies[0].rows,tr=>Array.from(tr.querySelectorAll('td'),n=>Number(n.title)));
          if(el("profilePlot").querySelectorAll("polyline").length!==2)throw Error("profile lines");
          if(/NaN|Infinity/.test(el("profilePlot").outerHTML))throw Error("profile drawing");
          out.push([i,j,metric,p,values,csv()]);
        }
      }
      return out;
    }"""
    for i in range(40):
        pairs = page.evaluate(query, i)
        assert len(pairs) == 40
        for j, (a, b, metric, point, values, raw) in enumerate(pairs):
            assert (a, b) == (i, j)
            verify_values(catalog[i][1], catalog[j][1], metric, point, values)
            verify_csv(raw, catalog[i], catalog[j])
    page.select_option("#baseCase", "Column")
    page.select_option("#baseTick", "4")
    page.select_option("#profileMetric", "remaining")
    page.select_option("#profilePoint", "mean")
    assert page.url.endswith("#MccColumn/20/from/Column/4/remaining/mean")
    page.reload()
    page.wait_for_selector("#profileTable td")
    assert (
        page.input_value("#baseTick") == "4"
        and page.input_value("#profileMetric") == "remaining"
    )
    assert (
        page.locator("#baseReport").get_attribute("href") == "Column/report.html?step=2"
    )
    with page.expect_download() as download:
        page.click("#profileCsv")
    verify_csv(download.value.path().read_bytes().decode(), catalog[3], catalog[-1])
    page.click("#profileSwap")
    assert page.url.endswith("#Column/4/from/MccColumn/20/remaining/mean")
    page.click("#profileMatch")
    assert (
        page.input_value("#baseCase") == "MccColumn"
        and page.input_value("#baseTick") == "4"
    )
    page.click("#profilePin")
    assert (
        page.locator("#profileTable tbody td:last-child").all_text_contents()
        == ["0"] * 5
    )
    assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    print(
        width,
        "1600 pressure pairs, 120000 profile CSV rows, swapping and bookmarks OK",
        flush=True,
    )
