"""Check the offline same-node displacement view against the 29 archived vector fields."""

import csv
import io
import json
import math
import re


def delta(x, y):
    return [1000 * (b - a) for a, b in zip(x, y, strict=True)]


def check_rows(raw, sample, mesh, a, b):
    table = list(csv.DictReader(io.StringIO(raw)))
    vectors = sample["displacements_m"]
    assert len(table) == len(mesh["nodes"])
    peak = -1
    for i, r in enumerate(table):
        assert r["sample"] == sample["id"]
        assert list(map(int, (r["from_index"], r["to_index"], r["node"]))) == [a, b, i]
        x, y = vectors[a][i], vectors[b][i]
        d = delta(x, y)
        for axis, k in enumerate("xyz"):
            assert float(r[k + "_m"]) == mesh["nodes"][i][axis]
            assert float(r["from_" + k + "_mm"]) == 1000 * x[axis]
            assert float(r["to_" + k + "_mm"]) == 1000 * y[axis]
            assert float(r["d" + k + "_mm"]) == d[axis]
        assert math.isclose(float(r["distance_mm"]), math.hypot(*d), rel_tol=1e-14)
        peak = max(peak, float(r["distance_mm"]))
    return peak


def check_history(raw, sample, a, node):
    table = list(csv.DictReader(io.StringIO(raw)))
    vectors = sample["displacements_m"]
    assert len(table) == len(vectors)
    for i, r in enumerate(table):
        assert r["sample"] == sample["id"] and r["stage"] == sample["frames"][i]["name"]
        assert list(map(int, (r["node"], r["from_index"], r["stage_index"]))) == [
            node,
            a,
            i,
        ]
        d = delta(vectors[a][node], vectors[i][node])
        assert [float(r["u" + k + "_mm"]) for k in "xyz"] == [
            x * 1000 for x in vectors[i][node]
        ]
        assert [float(r["d" + k + "_mm"]) for k in "xyz"] == d
        assert math.isclose(float(r["distance_mm"]), math.hypot(*d), rel_tol=1e-14)


def check_shape(page, sample, mesh):
    # Check that the deformed quadratic edge passes through its own midpoint.
    # The drawn endpoints and middle nodes are independently selectable.
    shapes, points = page.evaluate("""()=>{
      const svg=document.getElementById('deform');
      const lines=Array.from(svg.querySelectorAll('[data-shape=target]'),e=>e.getAttribute('d'));
      const points=Array.from(svg.querySelectorAll('circle'),e=>[Number(e.dataset.id),Number(e.getAttribute("cx")),Number(e.getAttribute("cy"))]);
      return [lines,points];
    }""")
    by_node = {i: (x, y) for i, x, y in points}
    assert len(by_node) == len(mesh["nodes"])
    assert len(shapes) > 0
    edges = {}
    for j, tet in enumerate(mesh["tetrahedra"]):
        for a in tet:
            for b in tet:
                if a >= b:
                    continue
                mid = None
                if mesh.get("tetrahedra10"):
                    center = [
                        (x + y) / 2
                        for x, y in zip(mesh["nodes"][a], mesh["nodes"][b], strict=True)
                    ]
                    (mid,) = [
                        i
                        for i in mesh["tetrahedra10"][j][4:]
                        if mesh["nodes"][i] == center
                    ]
                edges[a, b] = mid
    assert len(edges) == len(shapes)
    for ((a, b), mid), shape in zip(edges.items(), shapes, strict=True):
        coords = list(map(float, shape.translate(str.maketrans("MLQ", "   ")).split()))
        assert tuple(coords[:2]) == by_node[a] and tuple(coords[-2:]) == by_node[b]
        if mid is None:
            assert len(coords) == 4 and "L" in shape
        else:
            assert len(coords) == 6 and "Q" in shape
            curve = [
                (coords[i] + 2 * coords[i + 2] + coords[i + 4]) / 4 for i in range(2)
            ]
            assert math.dist(curve, by_node[mid]) < 1e-10, (sample["id"], a, b, mid)


def inspect(page, folder, width):
    root = (folder / "index.html").as_uri()
    (raw,) = re.findall(
        r"^const samples=(.+);$",
        (folder / "index.html").read_text(encoding="utf8"),
        re.MULTILINE,
    )
    samples = json.loads(raw)
    page.goto(root + "#stage/Column/1/from/0")
    page.wait_for_selector("#moveCsv")
    count = visits = 0
    for j, sample in enumerate(samples):
        mesh = json.loads((folder / sample["id"] / "mesh.json").read_bytes())
        page.locator("#samples button").nth(j).click()
        assert page.locator("#deform circle").count() == len(mesh["nodes"])
        assert page.locator('#deform [data-shape="target"]').count() > 0
        check_shape(page, sample, mesh)
        cases = page.evaluate("""()=>{
          const el=id=>document.getElementById(id),out=[];
          const choose=(k,i)=>{el(k).value=i;el(k).dispatchEvent(new Event('change'))};
          const csv=id=>decodeURIComponent(el(id).href.split(',')[1]);
          for(let a=0;a<el('fromStage').length;a++){
            choose('fromStage',a);
            for(let b=0;b<el('toStage').length;b++){
              choose('toStage',b);
              const vector=Array.from(el('moveTable').querySelectorAll('tbody td:last-child'),c=>Number(c.title));
              const path=el('deform').querySelector('[data-shape=base]').getAttribute('d');
              if(/NaN|Infinity/.test(path))throw Error('invalid geometry');
              out.push([a,b,Number(el('moveNode').value),vector,csv('moveCsv'),csv('historyCsv')]);
            }
          }
          return out;
        }""")
        for a, b, node, vector, raw, history in cases:
            peak = check_rows(raw, sample, mesh, a, b)
            check_history(history, sample, a, node)
            u = sample["displacements_m"]
            assert vector == delta(u[a][node], u[b][node])
            assert math.isclose(math.hypot(*vector), peak, rel_tol=1e-14)
            count += 1
            visits += len(mesh["nodes"])
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    assert (count, visits) == (197, 9882)
    page.goto(root + "#stage/WetCycle/3/from/2")
    page.locator("#key").filter(has_text="recontact").wait_for()
    page.locator('#deform circle[data-id="12"]').dispatch_event("click")
    assert page.input_value("#moveNode") == "12"
    check_shape(
        page, samples[2], json.loads((folder / "WetCycle/mesh.json").read_bytes())
    )
    for field in ("norm", "x", "y", "z"):
        page.select_option("#moveField", field)
        for view in ("xz", "yz", "xy", "iso"):
            page.select_option("#moveView", view)
            assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    page.select_option("#moveScale", "true")
    assert page.locator("#deform").get_attribute("data-factor") == "1"
    assert page.url.endswith("#stage/WetCycle/3/from/2/node/12/z/iso/true")
    page.reload()
    assert (
        page.input_value("#moveNode") == "12" and page.input_value("#moveField") == "z"
    )
    assert page.input_value("#moveScale") == "true"
    page.click("#movePeer")
    assert page.input_value("#moveNode") == "4"
    page.locator("#moveHistory button").nth(4).click()
    assert page.input_value("#toStage") == "4" and page.input_value("#moveNode") == "4"
    page.click("#swap")
    assert page.input_value("#fromStage") == "4"
    assert page.input_value("#moveNode") == "4"
    for key in ("moveCsv", "historyCsv"):
        with page.expect_download() as download:
            page.click("#" + key)
        assert download.value.path().read_bytes().decode() == page.eval_on_selector(
            "#" + key, "a=>decodeURIComponent(a.href.split(',')[1])"
        )
    page.click("#movePeak")
    assert page.input_value("#moveNode") != "4"
    page.goto(root + "#stage/Column/1/from/0/node/999/invalid/unknown/scale")
    page.locator("#key").filter(has_text="small_reload").wait_for()
    assert int(page.input_value("#moveNode")) < 12
    assert page.input_value("#moveField") == "norm"
    page.goto(root)
    page.reload()
    print(
        width,
        "197 pairs, 9882 node displacements, history, views and bookmarks OK",
        flush=True,
    )
