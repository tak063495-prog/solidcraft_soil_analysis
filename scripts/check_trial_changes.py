"""Check every ordered pair of stages using the five archived CSV files."""

import csv
import io
import json
import math
import re

COLUMNS = [
    "sample",
    "from_index",
    "from_stage",
    "to_index",
    "to_stage",
    "metric",
    "unit",
    "from_value",
    "to_value",
    "difference",
    "difference_unit",
]
UNITS = {
    "max_total_norm_mm": "mm",
    "min_total_z_mm": "mm",
    "effective_contact_kpa": "kPa",
    "opening_percent": "%",
    "sliding_percent": "%",
    "independent_relative_force_residual": "1",
}


def check_csv(raw, sample, source, target):
    rows = csv.reader(io.StringIO(raw, newline=""))
    assert next(rows) == COLUMNS
    expected = [k for k in UNITS if source.get(k) or target.get(k)]
    for key, row in zip(expected, rows, strict=True):
        unit = UNITS[key]
        assert row[:7] == [
            sample,
            source["frame_index"],
            source["name"],
            target["frame_index"],
            target["name"],
            key,
            unit,
        ]
        assert len(row) == len(COLUMNS) and row[-1] == ("pp" if unit == "%" else unit)
        a, b = map(float, (source[key], target[key]))
        assert list(map(float, row[7:10])) == [a, b, b - a]
    return expected


def inspect(page, folder, width):
    from playwright.sync_api import expect

    root = (folder / "index.html").as_uri()
    home = (folder / "index.html").read_text(encoding="utf8")
    samples = json.loads(re.search(r"^const samples=(.+);$", home, re.MULTILINE)[1])
    page.goto(root + "#stage/Column/1")
    expect(page.locator("#key")).to_have_text("small_reload")
    page.click("#changes summary")
    expect(page).to_have_url(root + "#stage/Column/1/from/0")
    count = 0
    for j, s in enumerate(samples):
        sample = s["id"]
        with (folder / sample / "stage-summary.csv").open(
            encoding="utf8", newline=""
        ) as f:
            records = list(csv.DictReader(f))
        for record, frame in zip(records, s["frames"], strict=True):
            record["name"] = frame["name"]
        page.locator("#samples button").nth(j).click()
        assert page.input_value("#fromStage") == "0"
        # Drive the actual menus and collect their exported and displayed values.
        results = page.evaluate("""() => {
          const at=id=>document.getElementById(id),result=[];
          function choose(id,k){
            at(id).value=k;
            at(id).dispatchEvent(new Event("change",{bubbles:true}));
          }
          const n=at('fromStage').options.length;
          if(n!==at('toStage').options.length)throw Error("different stage lists");
          for(let i=0;i<n;i++){
            choose("fromStage",i);
            for(let k=0;k<n;k++){
              choose("toStage",k);
              result.push([i,k,location.hash,at("swap").disabled,at("useCurrent").disabled,
                at("changeCsv").download,decodeURIComponent(at("changeCsv").href.split(",")[1]),
                [...at("changeRows").rows].map(tr=>[tr.dataset.metric,...Array.from(tr.cells).slice(1).map(td=>[td.title,td.textContent])]),
                document.documentElement.scrollWidth<=innerWidth]);
            }
          }
          return result;
        }""")
        assert [(x[0], x[1]) for x in results] == [
            (a, b) for a in range(len(records)) for b in range(len(records))
        ]
        for a, b, anchor, disabled, fixed, filename, raw, cells, fits in results:
            assert fits and anchor == f"#stage/{sample}/{b}/from/{a}"
            assert disabled == fixed == (a == b)
            assert filename == f"{sample}-{b:02}-minus-{a:02}.csv"
            fields = check_csv(raw, sample, records[a], records[b])
            assert [c[0] for c in cells] == fields
            for metric, *values in cells:
                x, y = float(records[a][metric]), float(records[b][metric])
                for (title, text), v in zip(values, (x, y, y - x), strict=True):
                    assert float(title) == v and math.isclose(
                        float(text.replace("−", "-")), v, rel_tol=5.01e-4
                    )
            count += 1
    assert count == 197
    # A bookmark restores the source, the target and the expanded comparison.
    page.goto(root + "#stage/WetCycle/3/from/2")
    expect(page.locator("#key")).to_have_text("recontact")
    page.reload()
    assert page.input_value("#fromStage") == "2" and page.input_value("#toStage") == "3"
    assert page.is_visible("#changeRows") and page.inner_text("#key") == "recontact"
    page.click("#swap")
    assert page.url.endswith("#stage/WetCycle/2/from/3")
    assert page.inner_text("#key") == "open"
    page.click("#useCurrent")
    assert page.locator("#swap").is_disabled()
    page.click("#nextStage")
    assert page.url.endswith("#stage/WetCycle/3/from/2")
    with page.expect_download() as pending:
        page.click("#changeCsv")
    assert pending.value.suggested_filename == "WetCycle-03-minus-02.csv"
    assert pending.value.path().read_bytes().decode("utf8") == page.eval_on_selector(
        "#changeCsv", 'a=>decodeURIComponent(a.href.split(",")[1])'
    )
    page.click("#changes summary")
    expect(page).to_have_url(root + "#stage/WetCycle/3")
    page.goto(root + "#stage/WetCycle/3/from/99")
    assert not page.is_visible("#changeRows")
    page.goto(root)
    print(
        width,
        count,
        "ordered stage pairs, values, differences, CSV and bookmarks OK",
        flush=True,
    )
