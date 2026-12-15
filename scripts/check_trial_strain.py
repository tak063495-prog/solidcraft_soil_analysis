"""Verify element means by integrating displacements over the four faces."""

import base64
import csv
import io
import json
import math
import re
from fractions import Fraction
from itertools import combinations

AXES = ("xx", "yy", "zz", "xy", "yz", "xz", "volume")


def face_rule(nodes, ids):
    """Divergence theorem on a straight-sided tetrahedron.

    For a quadratic triangle the mean of its interpolant is the mean
    of its three edge nodes. Its vertex functions have integral zero.
    """
    terms = {}
    vertices = ids[:4]
    volume = None
    for opposite in vertices:
        face = [i for i in vertices if i != opposite]
        p, q, r = (nodes[i] for i in face)
        a, b, h = ([v[k] - p[k] for k in range(3)] for v in (q, r, nodes[opposite]))
        normal = [a[i] * b[j] - b[i] * a[j] for i, j in ((1, 2), (2, 0), (0, 1))]
        dot = sum(h[i] * normal[i] for i in range(3))
        assert dot != 0
        vol = abs(dot) / 6
        if volume is not None:
            assert vol == volume
        volume = vol
        if dot > 0:
            normal = [-v for v in normal]
        if len(ids) == 10:
            midpoints = {
                tuple((nodes[i][k] + nodes[j][k]) / 2 for k in range(3))
                for i, j in combinations(face, 2)
            }
            face = [i for i in ids[4:] if nodes[i] in midpoints]
            assert len(face) == 3
        for node in face:
            w = terms.setdefault(node, [Fraction()] * 3)
            for k in range(3):
                w[k] += normal[k] / (6 * vol)
    return terms, volume


def reference(mesh, stages):
    points = [tuple(Fraction(x) for x in v) for v in mesh["nodes"]]
    tets = mesh.get("tetrahedra10", mesh["tetrahedra"])
    rules = [face_rule(points, ids) for ids in tets]
    result = []
    for field in stages:
        vectors = [[Fraction(x) for x in v] for v in field]
        table = []
        for terms, _ in rules:

            def flux(i, j, coeff=terms, vectors=vectors):
                return sum(vectors[n][i] * weight[j] for n, weight in coeff.items())

            xx, yy, zz = (flux(i, i) for i in range(3))
            table.append(
                (
                    xx,
                    yy,
                    zz,
                    flux(0, 1) + flux(1, 0),
                    flux(1, 2) + flux(2, 1),
                    flux(0, 2) + flux(2, 0),
                    xx + yy + zz,
                )
            )
        for z in (0, 1):
            cells = [
                i
                for i, t in enumerate(tets)
                if min(points[j][2] for j in t) == Fraction(z, 2)
            ]
            vol = sum(rules[i][1] for i in cells)
            assert len(cells) == 6 and vol == Fraction(1, 2)
            table.append(
                tuple(
                    sum(table[i][k] * rules[i][1] for i in cells) / vol
                    for k in range(7)
                )
            )
        result.append(table)
    return result


def compare(values, expected):
    assert len(values) == len(expected)
    for x, v in zip(values, expected, strict=True):
        assert float(x) == float(v * 10**6), (x, v)


def check_row(r, s, ref, a, b, j):
    assert r["sample"] == s["id"] and int(r["from"]) == a and int(r["to"]) == b
    assert (
        r["reference_stage"] == s["frames"][a]["name"]
        and r["target_stage"] == s["frames"][b]["name"]
    )
    assert r["kind"] == ("element" if j < 12 else "layer_mean")
    assert r["index"] == (str(j) if j < 12 else "")
    assert r["layer"] == ("lower" if j < 6 or j == 12 else "upper")
    assert float(r["volume_m3"]) == (1 / 12 if j < 12 else 0.5)
    left, right = ref[a][j], ref[b][j]
    for key, values in (
        ("from", left),
        ("to", right),
        ("change", [y - x for x, y in zip(left, right, strict=True)]),
    ):
        compare([r[f"{key}_{k}_microstrain"] for k in AXES], values)


def check_page(data, folder):
    (payload,) = re.findall(
        r"^const \[samples,names,fields\]=(.+);$",
        (folder / "strain.html").read_text(encoding="utf8"),
        re.MULTILINE,
    )
    cases, _, axes = json.loads(payload)
    assert tuple(axes) == AXES
    references = []
    for item, s in zip(cases, data, strict=True):
        mesh = json.loads(base64.b64decode(s["downloads"]["mesh.json"], validate=True))
        assert item["id"] == s["id"] and item["points"] == mesh["nodes"]
        assert item["stages"] == [f["name"] for f in s["frames"]]
        for cell, tet in zip(
            item["cells"], mesh.get("tetrahedra10", mesh["tetrahedra"]), strict=True
        ):
            assert cell["nodes"] == tet and cell["vertices"] == tet[:4]
        ref = reference(mesh, s["displacements_m"])
        references.append(ref)
        for a, left in enumerate(ref):
            for j, row in enumerate(left):
                compare(item["total"][a][j], row)
            for b, right in enumerate(ref):
                for j, row in enumerate(right):
                    compare(
                        item["diff"][a][b][j],
                        [v - x for v, x in zip(row, left[j], strict=True)],
                    )
    return references


def read(text):
    return list(csv.DictReader(io.StringIO(text)))


def download(page, selector):
    with page.expect_download() as saved:
        page.click(selector)
    return read(saved.value.path().read_bytes().decode("ascii"))


def inspect(home, folder, width):
    (raw,) = re.findall(
        r"^const samples=(.+);$",
        (folder / "index.html").read_text(encoding="utf8"),
        re.MULTILINE,
    )
    data = json.loads(raw)
    ref = check_page(data, folder)
    with home.expect_popup() as event:
        home.click("#strainLink")
    page = event.value
    base = (folder / "strain.html").as_uri()
    page.set_viewport_size({"width": width, "height": 920})
    page.wait_for_selector("#bars button")
    assert page.url == home.locator("#strainLink").evaluate("a=>a.href")
    count = 0
    for j, s in enumerate(data):
        page.select_option("#sample", str(j))
        assert page.locator("#bars button").count() == 12
        assert page.locator("#diagram circle").count() == (4 if j < 2 else 10)
        assert page.is_visible("#peer") == (j in (2, 3))
        n = len(s["frames"])
        assert page.locator("#historyRows tr").count() == n
        for a in range(n):
            page.select_option("#from", str(a))
            rows = page.evaluate("""async()=>{
              const byId=id=>document.getElementById(id);
              const set=(id,v)=>{byId(id).value=v;byId(id).dispatchEvent(new Event("change"))};
              const all=[];
              for(let i=0;i<byId('to').options.length;i++){
                set('to',i);
                const list=[];
                for(let c=0;c<7;c++){
                  set('component',c);
                  list.push([...byId('bars').children].map(b=>Number(b.lastChild.textContent)));
                }
                all.push([list,await (await fetch(byId('csv').href)).text(),
                  document.documentElement.scrollWidth>innerWidth]);
              }
              return all;
            }""")
            assert len(rows) == n
            for b, (table, text, overflow) in enumerate(rows):
                assert not overflow
                exported = read(text)
                assert len(exported) == 14
                for cell, r in enumerate(exported):
                    check_row(r, s, ref[j], a, b, cell)
                    if cell < 12:
                        for col, key in enumerate(AXES):
                            assert math.isclose(
                                table[col][cell],
                                float(r[f"change_{key}_microstrain"]),
                                rel_tol=0.00051,
                            )
                count += 1
        page.select_option("#from", "0")
        page.select_option("#component", "2")
        page.click("#peak")
        picked = int(page.url.split("/")[-1])
        delta = [abs(row[2] - ref[j][0][i][2]) for i, row in enumerate(ref[j][-1][:12])]
        assert float(delta[picked]) == float(max(delta))
        for i, r in enumerate(download(page, "#csv")):
            check_row(r, s, ref[j], 0, n - 1, i)
        history = download(page, "#historyCsv")
        assert len(history) == n
        for b, r in enumerate(history):
            check_row(r, s, ref[j], 0, b, picked)
        page.click("#swap")
        assert page.input_value("#to") == "0" and page.input_value("#from") == str(
            n - 1
        )
        page.locator("#bars button").nth(9).click()
        page.locator("#values button").nth(3).click()
        page.locator("#historyRows button").nth(1).click()
        assert page.url.endswith(f"#{s['id']}/1/{n - 1}/xy/9")
        shape = page.locator("#diagram polygon").first.get_attribute("points")
        page.click("#rotate")
        assert page.locator("#diagram polygon").first.get_attribute("points") != shape
        page.reload()
        assert page.input_value("#component") == "3" and "09" in page.inner_text(
            "#cell"
        )
        if j in (2, 3):
            page.click("#peer")
            page.wait_for_function(
                f'document.getElementById("sample").value==="{5 - j}"'
            )
            assert page.url.endswith(f"/1/{n - 1}/xy/9")
    assert count == 197
    for invalid in (
        "Column/2/-1/xy/1",
        "WetCycle/1/2/xy/99",
        "WetRefined/1/2/bad/1",
        "Unknown/1/2/xy/0",
    ):
        page.goto(base + "#" + invalid)
        page.wait_for_function('document.getElementById("component").value==="2"')
        assert page.input_value("#sample") == "0" and page.input_value("#to") == "1"
    page.goto(base + "#WetCycle/3/2/zz/8")
    page.wait_for_function('document.getElementById("sample").value==="2"')
    node = page.locator("#nodeLinks a").last
    link = node.evaluate("a=>a.href")
    node.click()
    page.wait_for_selector("#moveNode")
    assert (
        page.url == link
        and page.input_value("#moveNode") == link.split("/node/")[1].split("/")[0]
    )
    assert (
        page.locator("#strainLink").get_attribute("href")
        == "strain.html#WetCycle/3/2/zz/0"
    )
    page.close()
    print(
        width,
        "verified 197 strain comparisons, all 2758 CSV rows, seven fields and node links",
        flush=True,
    )
