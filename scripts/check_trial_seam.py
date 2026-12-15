"""Exercise the two-sided view using the original node vectors, independently of its catalog."""

import csv
import io
import json
import math
import re


def close(actual, expected):
    assert len(actual) == len(expected)
    for a, b in zip(actual, expected, strict=True):
        assert math.isclose(float(a), b, rel_tol=1e-14, abs_tol=1e-13), (a, b)


def vectors(sample, step, pair, basis):
    values = sample["displacements_m"]
    a, b = [
        [
            1000 * (v - (values[0][node][k] if basis == "initial" else 0))
            for k, v in enumerate(values[step][node])
        ]
        for node in pair[:2]
    ]
    r = [y - x for x, y in zip(a, b, strict=True)]
    return a, b, r + [math.hypot(*r[:2])]


def difference(samples, step, pair, basis):
    first, second = [vectors(s, step, pair, basis) for s in samples[:2]]
    result = {}
    for left, right, side in zip(first, second, ("a", "b", "relative"), strict=True):
        for x, y, axis in zip(left, right, "xyzH"):
            key = "horizontal" if axis == "H" else side + "_" + axis
            for name, value in zip(("03", "04", "diff"), (x, y, y - x), strict=True):
                result[key + "_" + name + "_mm"] = value
    return result


def check_download(page, samples, grid, basis, comparison):
    with page.expect_download() as file:
        page.click("#compareCsv" if comparison else "#seamCsv")
    assert file.value.suggested_filename.endswith("-" + basis + ".csv")
    table = list(csv.DictReader(io.StringIO(file.value.path().read_bytes().decode())))
    assert len(table) == (63 if comparison else 207)
    lines = iter(table)
    for sample in samples[:1] if comparison else samples:
        for step, frame in enumerate(sample["frames"]):
            for pair in grid:
                row = next(lines)
                assert int(row.pop("stage_index")) == step
                assert row.pop("stage") == frame["name"]
                assert row.pop("reference") == basis
                close(
                    [row.pop(k) for k in ("node_a", "node_b", "x_m", "y_m", "z_m")],
                    pair,
                )
                if comparison:
                    expected = difference(samples, step, pair, basis)
                else:
                    assert row.pop("sample") == sample["id"]
                    a, b, r = vectors(sample, step, pair, basis)
                    keys = [
                        side + "_" + axis + "_mm"
                        for side in ("a", "b", "relative")
                        for axis in "xyz"
                    ] + ["horizontal_mm"]
                    expected = dict(zip(keys, a + b + r, strict=True))
                assert set(row) == set(expected)
                close([row[key] for key in expected], list(expected.values()))


def inspect(home, folder, width):
    root = (folder / "index.html").as_uri()
    (raw,) = re.findall(
        r"^const samples=(.+);$",
        (folder / "index.html").read_text(encoding="utf8"),
        re.MULTILINE,
    )
    samples = json.loads(raw)[2:]
    grid = []
    for sample in samples:
        mesh = json.loads((folder / sample["id"] / "mesh.json").read_bytes())
        nodes = mesh["nodes"]
        a, b = (mesh["node_sets"]["Seam:" + k] for k in "ab")
        pairs = [[i, next(j for j in b if nodes[i] == nodes[j]), *nodes[i]] for i in a]
        pairs.sort(key=lambda p: (-p[3], p[2]))
        if not grid:
            grid = pairs
        assert grid == pairs and len(grid) == 9
    for i in (0, 1, 3, 4, 2):
        home.locator("#samples button").nth(i).click()
        assert home.locator("#seamLink").is_visible() == (i >= 2)
        if i >= 2:
            assert home.get_attribute("#seamLink", "href").startswith(
                "seam.html#" + samples[i - 2]["id"] + "/"
            )
    home.goto(root + "#stage/WetCycle/3")
    home.locator("#key").filter(has_text="recontact").wait_for()
    with home.expect_popup() as tab:
        home.click("#seamLink")
    page = tab.value
    page.set_viewport_size({"width": width, "height": 880})
    page.wait_for_selector("#map button")
    assert page.url.endswith("seam.html#WetCycle/3/4/z/total")
    page.select_option("#example", "2")
    assert page.input_value("#stage") == "4" and page.is_hidden("#compare")
    page.select_option("#axis", "x")
    page.select_option("#reference", "initial")
    page.locator("#history button").nth(8).click()
    page.locator("#map button").nth(4).click()
    page.reload()
    assert page.url.endswith("#SeepageReset/8/30/x/initial")
    for key, node in (("lower", 30), ("upper", 37)):
        assert (
            page.get_attribute("#" + key, "href")
            == f"index.html#stage/SeepageReset/8/from/0/node/{node}/x/iso/auto"
        )
    page.goto((folder / "seam.html").as_uri() + "#WetCycle/3/37/z/initial")
    page.wait_for_function("location.hash==='#WetCycle/3/30/z/total'")
    count = 0
    for basis in ("total", "initial"):
        page.select_option("#example", "0")
        page.select_option("#reference", basis)
        for compare in (False, True):
            check_download(page, samples, grid, basis, compare)
        result = page.evaluate("""()=>{
          const el=id=>document.getElementById(id),out=[];
          const select=(id,i)=>{el(id).value=i;el(id).dispatchEvent(new Event("change"))};
          const numbers=id=>Array.from(el(id).children,e=>Number(e.dataset.value));
          const cols=id=>Array.from(el(id).querySelectorAll("tbody td"),e=>Number(e.title));
          const active=id=>Array.from(el(id).children).findIndex(e=>e.ariaPressed==="true");
          for(let j=0;j<3;j++){
            select("example",j);
            for(const field of ["x","y","z","xy"]){
              select("axis",field);
              for(let i=0;i<el("stage").length;i++){
                select("stage",i);
                el("peak").click();
                const peak=active("map");
                for(let p=0;p<9;p++){
                  el("map").children[p].click();
                  if(active("map")!==p||active("history")!==i||el("compare").hidden!==(j===2))throw Error("selection");
                  out.push([j,field,i,p,peak,numbers("map"),numbers("history"),cols("components"),j===2?[]:cols("comparison")]);
                }
                if(document.documentElement.scrollWidth>innerWidth)throw Error("overflow");
              }
            }
          }
          return out;
        }""")
        for j, field, i, p, peak, plane, history, components, compared in result:
            k = ("x", "y", "z", "xy").index(field)
            s = samples[j]
            series = [
                vectors(s, t, grid[p], basis)[2][k] for t in range(len(s["frames"]))
            ]
            expected = [vectors(s, i, q, basis)[2][k] for q in grid]
            close(plane, expected)
            close([abs(plane[peak])], [max(map(abs, expected))])
            close(history, series)
            cols = vectors(s, i, grid[p], basis)
            close(components, [col[axis] for axis in range(3) for col in cols])
            if j != 2:
                d = difference(samples, i, grid[p], basis)
                close(
                    compared,
                    [
                        v
                        for key, v in d.items()
                        if key.startswith(("relative_", "horizontal_"))
                    ],
                )
            count += 1
    assert count == 1656
    page.close()
    home.goto(root)
    home.reload()
    print(
        width,
        "1656 joint selections, opposing sides, 04 minus 03 and 540 CSV rows OK",
        flush=True,
    )
