"""Check the portable section renderer, maps and downloads offline using Edge."""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from playwright.sync_api import sync_playwright

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
XY = HERE.with_name("2026-12-12-griffiths-levels") / "xy1-ny1"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def slope(page):
    row = read(XY / "level.json")
    reference = ROOT / "tests/data/griffiths_2d_reference.json"
    retained = XY / "samples.json.gz"
    assert sha(reference) == row["reference_file_sha256"]
    assert sha(retained) == row["samples_sha256"]
    assert page.evaluate("data.source") == row["files_sha256"]["result.json"]
    ref = read(reference)
    xy = [p[1:3] for p in ref["nodes"]]
    samples = json.loads(gzip.decompress(retained.read_bytes()))
    assert len(xy) == 661 and set(samples) == {"0.0", "0.5", "1.0"}
    errors = []
    for depth, values in samples.items():
        result = page.evaluate(
            """([at,coords])=>{
            $('side').value=at===1?'-1':'1';
            slice(at,true);
            const w=new Float64Array(10);
            return {area:parts.reduce((a,s)=>a+s.area,0),values:coords.map(([x,y])=>{
                const s=parts.find(o=>weights(o,x,y,w));
                return s?['totalX','totalZ'].map(k=>evaluate(s,w,frame(),k)):null;
            })};
        }""",
            [float(depth), xy],
        )
        assert abs(result["area"] - 220) < 1e-9
        assert len(result["values"]) == 661
        assert None not in result["values"], [
            i for i, v in enumerate(result["values"]) if v is None
        ][:10]
        diff = np.abs(np.asarray(values) * 1000 - np.asarray(result["values"]))
        assert float(diff.max()) < 1e-10
        errors.append(float(diff.max()))
    return {"coordinate_pairs": 1983, "max_component_difference_mm": max(errors)}


def polynomial(page):
    # Exercise both orders away from the nodes. Check signed fields as
    # well as the norm, computed after vector interpolation.
    return page.evaluate("""()=>{
        const origCells=data.cells,origPoints=data.xyz;
        const xyz=[[1,1,1],[3,1,1],[1,3,1],[1,1,3]];
        for(const [i,j] of edges)xyz.push(xyz[i].map((v,k)=>(v+xyz[j][k])/2));
        data.xyz=xyz;
        let count=0,err=0;
        for(const n of [4,10]){
            data.cells=[Array.from({length:n},(_,i)=>i)];
            const fun=([x,y,z])=>x-3*y+2*z+(n===10?x*x-2*y*z+z*z+3*x*y:0);
            const f={cells:[[1,2,3,4,5]],total:xyz.map(p=>[1,2,fun(p)])};
            for(const axis of [0,1,2]){
                const s=section(0,axis,1.2,1),w=new Float64Array(10);
                for(let i=0;i<=8;i++)for(let j=0;j<=8-i;j++){
                    const u=1+i/5,v=1+j/5,p=[u,v];p.splice(axis,0,1.2);
                    if(!weights(s,u,v,w))throw Error('missing inside point');
                    err=Math.max(err,Math.abs(fun(p)-evaluate(s,w,f,'totalZ')),
                        Math.abs(Math.hypot(1,2,fun(p))-evaluate(s,w,f,'totalN')));
                    count++;
                }
                if(weights(s,2,2,w)) throw Error('outside');
            }
        }
        data.xyz=origPoints;data.cells=origCells;
        return {count,err};
    }""")


def partial(page, output):
    record = read(HERE.with_name("2026-12-13-joint-kernel") / "production.json")
    assert page.evaluate("data.solver") == record["solver_sha256"]
    assert (
        page.evaluate("data.source")
        == record["groups"]["series"]["partial-legacy-4"]["result_sha256"]
    )
    poly = polynomial(page)
    assert poly["count"] == 270 and poly["err"] < 1e-12
    assert "1.75 m²" in page.locator("#stats").inner_text()
    page.select_option("#stage", "0")
    assert "面積 2 m²" in page.locator("#stats").inner_text()
    page.fill("#px", "0.12")
    page.fill("#py", "0.8")
    page.locator("#probeForm button").click()
    assert page.evaluate("pin.id") in (13, 14, 15)
    page.check("#lock")
    locked = page.locator("#ticks").inner_text()
    page.select_option("#stage", "4")
    assert page.locator("#ticks").inner_text() == locked
    assert page.locator("#value").inner_text() == "—"
    assert page.locator("#history b").all_text_contents()[-2:] == ["—", "—"]
    with page.expect_download() as dl:
        page.click("#csv")
    with dl.value.path().open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 5 and all(len(m) == 21 and None not in m for m in rows)
    assert [m["active"] for m in rows] == ["1", "1", "1", "0", "0"]
    for row in rows[-2:]:
        assert all(s == "" for s in list(row.values())[6:])
    assert float(rows[0]["total_z_mm"]) == page.evaluate("""()=>{
        const w=new Float64Array(10),s=parts.find(o=>o.id===pin.id);
        weights(s,pin.x,pin.y,w);return evaluate(s,w,data.frames[0],'totalZ');
    }""")
    page.select_option("#field", "zz")
    assert not page.is_checked("#lock")
    page.click("#peak")
    page.check("#mesh")
    page.click("#map", position={"x": 100, "y": 100})
    page.select_option("#plane", "2")
    a = page.locator("#stats").inner_text()
    page.select_option("#side", "-1")
    b = page.locator("#stats").inner_text()
    assert "面積 1.5 m²" in a and "面積 2 m²" in b, (a, b)
    page.fill("#at", "0")
    page.press("#at", "Enter")
    page.locator("#at").blur()
    assert page.is_visible("#empty") and page.is_disabled("#peak")
    page.click("#middle")
    assert page.is_hidden("#empty")
    page.select_option("#plane", "0")
    page.select_option("#side", "1")
    page.select_option("#plane", "1")
    page.click("#peak")
    count = 0
    for k in page.evaluate("Object.keys(vars)"):
        page.select_option("#field", k)
        assert "NaN" not in page.locator("#ticks").inner_text()
        assert page.locator("#history button").count() == 5
        assert page.evaluate("!!peak&&Number.isFinite(peak.value)")
        count += 1
    for width in [320, 360, 540, 820, 960, 1160, 1440]:
        page.set_viewport_size({"width": width, "height": 820})
        page.evaluate(
            "()=>new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(()=>r(1))))"
        )
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth"), width
        if output and width in [360, 1440]:
            page.screenshot(path=str(output / f"partial-{width}.png"), full_page=True)
    return {"polynomial": poly, "fields": count, "widths": 7, "csv_frames": len(rows)}


def check(browser, paths, output):
    errors = []
    context = browser.new_context(viewport={"width": 1400, "height": 930}, offline=True)
    page = context.new_page()
    page.set_default_timeout(10000)
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on("console", lambda m: errors.append(m.text) if m.type == "error" else None)
    page.on(
        "request",
        lambda r: errors.append(r.url) if not r.url.startswith("file:") else None,
    )
    page.goto(paths[0].resolve().as_uri())
    if output:
        output.mkdir(parents=True, exist_ok=True)
        page.screenshot(path=str(output / "slope.png"), full_page=True)
    results = {"slope": slope(page)}
    page.goto(paths[1].resolve().as_uri())
    results["partial"] = partial(page, output)
    assert not errors, errors
    context.close()
    print(results)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("slope", type=Path)
    cli.add_argument("partial", type=Path)
    cli.add_argument("--browser", type=Path, required=True)
    cli.add_argument("--screens", type=Path)
    a = cli.parse_args()
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=str(a.browser), headless=True)
        check(browser, [a.slope, a.partial], a.screens)
        browser.close()
