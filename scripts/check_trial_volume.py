"""Check deformed volumes independently with symmetric point differences and a cubic rule."""

import base64
import json
import math
import re
from fractions import Fraction
from itertools import combinations

if __package__:
    from .check_trial_strain import download, read
    from .check_trial_strain import reference as mean_strains
else:
    from check_trial_strain import download, read
    from check_trial_strain import reference as mean_strains

# Barycentric numerators with denominator 12. Integration weights / 20.
CUBIC = [
    (-16, (3, 3, 3, 3)),
    *((9, tuple(6 if i == j else 2 for j in range(4))) for i in range(4)),
]
CORNERS = [tuple(12 if i == j else 0 for j in range(4)) for i in range(4)]


def determinant(rows):
    a, b, c = rows
    return (
        a[0] * b[1] * c[2]
        + a[1] * b[2] * c[0]
        + a[2] * b[0] * c[1]
        - a[2] * b[1] * c[0]
        - a[0] * b[2] * c[1]
        - a[1] * b[0] * c[2]
    )


def integrate(points, field, ids):
    old = [points[i] for i in ids[:4]]
    ref = determinant([[p[k] - old[0][k] for k in range(3)] for p in old[1:]])
    assert ref and len(ids) in (4, 10)
    coords = [[points[i][k] + field[i][k] for k in range(3)] for i in ids]
    unit = math.lcm(*(x.denominator for v in coords for x in v))
    coords = [[int(unit * x) for x in v] for v in coords]
    pairs = []
    for n in ids[4:]:
        (edge,) = [
            (i, j)
            for i, j in combinations(range(4), 2)
            if all(old[i][k] + old[j][k] == 2 * points[n][k] for k in range(3))
        ]
        pairs.append(edge)

    def evaluate(site):
        if pairs:
            weights = [x * (2 * x - 12) for x in site] + [
                4 * site[i] * site[j] for i, j in pairs
            ]
        else:
            weights = [12 * x for x in site]
        return [
            sum(v[k] * w for v, w in zip(coords, weights, strict=True))
            for k in range(3)
        ]

    def jacobian(site):
        # Along each reference coordinate the interpolant is at most quadratic.
        # Evaluate the polynomial on both sides, including outside the cell.
        deriv = []
        for k in range(1, 4):
            a, b = list(site), list(site)
            a[k] += 1
            a[0] -= 1
            b[k] -= 1
            b[0] += 1
            deriv.append([x - y for x, y in zip(evaluate(a), evaluate(b), strict=True)])
        return Fraction(determinant(deriv), (24 * unit) ** 3) / ref

    values = [jacobian(site) for _, site in CUBIC]
    ratio = sum(w * v for (w, _), v in zip(CUBIC, values, strict=True)) / 20
    return abs(ref) * ratio / 6, values + [jacobian(site) for site in CORNERS]


def reference(mesh, stages):
    tets = mesh.get("tetrahedra10", mesh["tetrahedra"])
    points = [tuple(Fraction(x) for x in v) for v in mesh["nodes"]]
    linear = mean_strains(mesh, stages)
    result = []
    for u, eps in zip(stages, linear, strict=True):
        field = [[Fraction(x) for x in v] for v in u]
        cells = []
        for i, tet in enumerate(tets):
            vol, samples = integrate(points, field, tet)
            cells.append((Fraction(1, 12), vol, eps[i][6] / 12, samples))
        for group in (cells[:6], cells[6:], cells[:]):
            cells.append(
                (
                    *[sum(x[k] for x in group) for k in range(3)],
                    [v for x in group for v in x[3]],
                )
            )
        result.append(cells)
    return result


def changes(a, b):
    d = b[1] - a[1]
    linear = b[2] - a[2]
    return [float(x * 10**6) for x in (d, linear, d - linear, d / a[0])]


def check_page(folder):
    def data(name, pattern):
        (text,) = re.findall(
            pattern, (folder / name).read_text(encoding="utf8"), re.MULTILINE
        )
        return json.loads(text)

    samples = data("index.html", r"^const samples=(.+);$")
    cases, _ = data("volume.html", r"^const \[samples,names\]=(.+);$")
    references = []
    for s, item in zip(samples, cases, strict=True):
        mesh = json.loads(base64.b64decode(s["downloads"]["mesh.json"], validate=True))
        history = reference(mesh, s["displacements_m"])
        references.append(history)
        assert item["id"] == s["id"] and item["stages"] == [
            f["name"] for f in s["frames"]
        ]
        assert len(history) == len(item["states"]) == len(item["changes"])
        for a, cells in enumerate(history):
            assert len(cells) == len(item["states"][a]) == len(item["initial"]) == 15
            for j, (old, vol, linear, sites) in enumerate(cells):
                total, change, small, lo, hi = item["states"][a][j]
                assert float(old) == item["initial"][j] and float(vol) == total
                assert change == float((vol - old) * 10**6) and small == float(
                    linear * 10**6
                )
                assert (
                    0
                    < Fraction(lo, 10**9)
                    <= min(sites)
                    <= max(sites)
                    <= Fraction(hi, 10**9)
                )
            for b, rows in enumerate(history):
                expected = [changes(x, y) for x, y in zip(cells, rows, strict=True)]
                assert expected == item["changes"][a][b]
    return samples, references, cases


def check_row(row, s, ref, case, a, b, j):
    assert row["sample"] == s["id"] and (int(row["from"]), int(row["to"])) == (a, b)
    assert (
        row["reference_stage"] == s["frames"][a]["name"]
        and row["target_stage"] == s["frames"][b]["name"]
    )
    assert row["region"] == ("element" if j < 12 else ("lower", "upper", "all")[j - 12])
    assert row["element"] == (str(j) if j < 12 else "")
    start, end = ref[a][j], ref[b][j]
    assert float(row["initial_m3"]) == float(start[0])
    assert float(row["from_m3"]) == float(start[1]) and float(row["to_m3"]) == float(
        end[1]
    )
    expected = changes(start, end)
    assert [
        float(row[key])
        for key in ("change_ml", "linear_ml", "difference_ml", "change_per_initial_ppm")
    ] == expected
    assert [
        int(row[key]) for key in ("target_j_lower_1e-9", "target_j_upper_1e-9")
    ] == case["states"][b][j][-2:]
    return expected


def inspect(home, folder, width):
    data, references, cases = check_page(folder)
    with home.expect_popup() as event:
        home.click("#volumeLink")
    page = event.value
    base = (folder / "volume.html").as_uri()
    page.set_viewport_size({"width": width, "height": 920})
    page.wait_for_selector("#regions button")
    assert page.url == home.locator("#volumeLink").evaluate("a=>a.href")
    order = [14, 12, 13, *range(12)]
    count = 0
    for idx, (s, ref, case) in enumerate(zip(data, references, cases, strict=True)):
        n = len(ref)
        page.select_option("#sample", str(idx))
        assert page.locator("#regions button").count() == 15
        assert (
            page.locator("#series button").count()
            == page.locator("#records tr").count()
            == n
        )
        assert page.is_visible("#peer") == (idx in (2, 3))
        for a in range(n):
            page.select_option("#from", str(a))
            outputs = page.evaluate("""async()=>{
              const el=id=>document.getElementById(id);
              const records=[];
              for(let b=0;b<el("to").options.length;b++){
                el("to").value=b;
                el("to").dispatchEvent(new Event("change"));
                const values=[...el("regions").children].map(button=>[
                  +button.dataset.index,Number(button.lastChild.textContent)
                ]);
                records.push([values,await (await fetch(el("cellsCsv").href)).text(),
                    document.documentElement.scrollWidth>innerWidth,el("peak").disabled,el("swap").disabled,
                    ["change","linear","gap"].map(id=>parseFloat(el(id).textContent)),el("limits").textContent]);
              }
              return records;
            }""")
            assert len(outputs) == n
            for b, (values, raw, overflow, no_gap, same, summary, bounds) in enumerate(
                outputs
            ):
                assert not overflow and same == (a == b)
                gaps = []
                for j, (code, value), row in zip(order, values, read(raw), strict=True):
                    expected = check_row(row, s, ref, case, a, b, j)
                    assert code == j and math.isclose(
                        value, expected[0], rel_tol=0.00051
                    )
                    if j == 14:
                        assert all(
                            math.isclose(x, y, rel_tol=0.00051)
                            for x, y in zip(summary, expected[:3], strict=True)
                        )
                        assert bounds == " 〜 ".join(
                            f"{x / 1e9:.9f}" for x in case["states"][b][14][-2:]
                        )
                    if j < 12:
                        gaps.append(expected[2])
                    count += 1
                assert no_gap == (not any(gaps))
        page.select_option("#from", "0")
        if page.is_enabled("#peak"):
            page.click("#peak")
            selected = int(page.input_value("#region"))
            gaps = [abs(changes(ref[0][j], ref[-1][j])[2]) for j in range(12)]
            assert gaps[selected] == max(gaps)
        page.locator('#regions [data-index="8"]').click()
        for j, row in zip(order, download(page, "#cellsCsv"), strict=True):
            check_row(row, s, ref, case, 0, n - 1, j)
        for b, row in zip(range(n), download(page, "#historyCsv"), strict=True):
            check_row(row, s, ref, case, 0, b, 8)
        page.click("#largest")
        picked = int(page.input_value("#to"))
        amounts = [abs(changes(ref[0][8], r[8])[0]) for r in ref]
        assert amounts[picked] == max(amounts)
        page.locator("#series button").last.click()
        page.click("#swap")
        page.locator("#records button").nth(1).click()
        assert page.url.endswith(f"#{s['id']}/1/{n - 1}/8")
        assert (
            page.locator("#strain").get_attribute("href")
            == f"strain.html#{s['id']}/1/{n - 1}/volume/8"
        )
        page.reload()
        assert page.input_value("#region") == "8" and page.input_value("#from") == str(
            n - 1
        )
        page.select_option("#region", "13")
        assert page.locator("#strain").get_attribute("href").endswith("/volume/6")
        if idx in (2, 3):
            page.click("#peer")
            page.wait_for_function(
                f'document.getElementById("sample").value==="{5 - idx}"'
            )
            assert page.url.endswith(f"/1/{n - 1}/13")
    assert count == 2955
    for invalid in (
        "WetCycle/1/2/15",
        "Column/3/0/0",
        "WetCycle/-1/2/0",
        "bad/1/0/2",
        "WetRefined/1/0/2/3",
    ):
        page.goto(base + "#" + invalid)
        page.wait_for_function("document.getElementById('sample').value==='0'")
        assert [page.input_value("#" + name) for name in ("from", "to", "region")] == [
            "0",
            "1",
            "14",
        ]
    page.goto(base + "#WetCycle/3/2/8")
    page.wait_for_function("document.getElementById('sample').value==='2'")
    page.click("#strain")
    page.wait_for_selector("#bars button")
    assert page.input_value("#component") == "6" and "08" in page.inner_text("#cell")
    page.goto(base + "#WetCycle/3/2/14")
    page.click("#home")
    page.wait_for_selector("#volumeLink")
    assert (
        page.locator("#volumeLink").get_attribute("href")
        == "volume.html#WetCycle/3/2/14"
    )
    page.close()
    print(
        width,
        "verified 197 volume comparisons, 2955 CSV rows, Jacobian bounds, histories and links",
        flush=True,
    )
