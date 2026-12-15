"""Compare the offline mesh inspector to the actual bundled solver inputs."""

import csv
import json


def node_rows(sample, mesh, group):
    cells = mesh.get("tetrahedra10", mesh["tetrahedra"])
    for i in sorted(mesh["node_sets"][group]):
        indices = [n for n, cell in enumerate(cells) if i in cell]
        regions = {mesh["region_ids"][n] for n in indices}
        yield {
            "sample": sample,
            "node": str(i),
            **{
                name + "_m": f"{v:g}"
                for name, v in zip("xyz", mesh["nodes"][i], strict=True)
            },
            "bodies": "|".join(
                r["body"] for r in mesh["regions"] if r["id"] in regions
            ),
            "elements": "|".join(map(str, indices)),
            "node_sets": "|".join(k for k, v in mesh["node_sets"].items() if i in v),
        }


def inspect(page, folder, width):
    page.click("#inputs summary")
    count = stages = groups = 0
    for index, sample in enumerate(
        ("Column", "MccColumn", "WetCycle", "WetRefined", "SeepageReset")
    ):
        src = folder / sample
        mesh = json.loads((src / "mesh.json").read_bytes())
        plan = json.loads((src / "stages.json").read_bytes())
        ground = json.loads((src / "ground.json").read_bytes())
        page.locator("#samples button").nth(index).click()
        assert page.locator("#meshView circle").count() == len(mesh["nodes"])
        assert page.input_value("#nodeSet") == "all"
        for n, material in enumerate(ground["materials"]):
            page.locator("#layers button").nth(n).click()
            expected = "修正 Cam Clay" if "mcc" in material else "Mohr-Coulomb"
            assert expected in page.inner_text("#matName")
            assert mesh["regions"][n]["body"] in page.inner_text("#parameters")
        graph = page.locator("#graph button")
        for n, item in enumerate([None, *plan["stages"]]):
            graph.nth(n).click()
            text = page.inner_text("#condition")
            assert text.startswith(f"{n:02} ")
            stages += 1
            if item is None:
                assert "初期水位" in text
            elif item["kind"] == "pressure":
                assert f"目標載荷圧 {item['target_pressure_kpa']:g} kPa" in text
            elif item["kind"] == "boundary":
                values = [
                    c["value_m"] * 1000 * item["target_factor"]
                    for c in plan["boundary"]["constraints"]
                    if c["node_set"] == "top"
                ]
                xyz = ", ".join(f"{v:g}" if v else "0" for v in values)
                assert f"({xyz}) mm" in text
                refinement = (
                    plan["settings"]
                    .get("boundary_refinements", {})
                    .get(item["name"], {})
                )
                expect = refinement.get("minimum_contact_substeps", "工程別の指定なし")
                assert f"接触の最小分割数 {expect}" in text
            elif item["kind"] == "hydrostatic_water":
                assert "目標水位 1 m" in text
            else:
                assert item["kind"] == "steady_seepage" and "外水位 0.75 m" in text
            assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
        for name in mesh["node_sets"]:
            page.select_option("#nodeSet", name)
            rows = list(node_rows(sample, mesh, name))
            assert page.locator("#nodeId option").count() == len(rows)
            with page.expect_download() as saved:
                page.click("#nodeCsv")
            assert (
                saved.value.suggested_filename
                == sample + "-" + name.replace(":", "-") + "-nodes.csv"
            )
            with saved.value.path().open(encoding="utf8", newline="") as stream:
                assert list(csv.DictReader(stream)) == rows
            groups += 1
            if name == "all":
                for row in rows:
                    page.select_option("#nodeId", row["node"])
                    summary = page.inner_text("#nodeInfo")
                    assert "節点 " + row["node"] + "　" in summary
                    assert row["elements"].replace("|", ", ") in summary
                    assert row["bodies"].replace("|", "・") in summary
                    count += 1
        first = page.locator('#meshView [data-node="0"]')
        before = first.get_attribute("cx")
        page.click("#rotate")
        assert first.get_attribute("cx") != before
        first.click()
        assert (
            page.input_value("#nodeId") == "0" and page.input_value("#nodeSet") == "all"
        )
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    assert (stages, count, groups) == (29, 186, 41)
    print(
        width,
        "input conditions for 29 stages, 186 nodes and 41 group CSVs OK",
        flush=True,
    )
    page.goto((folder / "index.html").as_uri())
