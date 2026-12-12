"""Exercise every field and stage of the generated page in an offline browser."""

import argparse
from pathlib import Path
from playwright.sync_api import sync_playwright


def exercise(browser, artifact, screens):
    context = browser.new_context(viewport=dict(width=1420, height=970), offline=True)
    page = context.new_page()
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on(
        "request",
        lambda r: errors.append(r.url) if not r.url.startswith("file:") else None,
    )
    page.on("console", lambda m: errors.append(m.text) if m.type == "error" else None)
    page.goto(artifact.resolve().as_uri())
    page.set_default_timeout(5000)
    if screens:
        page.screenshot(path=str(screens / "desktop.png"), full_page=True)
    selected = page.locator("#route")
    keys = [s.get_attribute("value") for s in selected.locator("option").all()]
    tests = 0
    for option in selected.locator("option").all():
        route = option.get_attribute("value")
        selected.select_option(route)
        info = page.evaluate(
            "JSON.parse(document.getElementById('study').textContent).routes[document.getElementById('route').value]"
        )
        assert len(info["fields"]) == 22
        assert page.locator("#fields tr").count() == 22
        assert (
            page.locator("#kpis .kpi b").first.inner_text() == f"{info['passed']} / 22"
        )
        for field, r in info["fields"].items():
            page.locator(f'[data-field="{field}"] button').evaluate(
                "button=>button.click()"
            )
            assert (
                page.locator("#fields .selected").get_attribute("data-field") == field
            )
            check = page.evaluate(
                """(field) => {
              const records = JSON.parse(document.getElementById('study').textContent);
              const rows = Array.from(document.querySelectorAll('#compare tbody tr'));
              if (rows.length !== Object.keys(records.routes).length) return false;
              const seen = new Set();
              for (const row of rows) {
                const key = row.querySelector('button').dataset.route;
                const r = records.routes[key], c = r.fields[field].common;
                const total = r.jobs.reduce((n,j)=>n+j.attempts,0);
                const rejects = total-r.jobs.reduce((n,j)=>n+j.accepted,0);
                const read = i=>Number(row.cells[i].innerText.replaceAll(',',''));
                const number = i=>row.cells[i].innerText === '—' ? null : read(i);
                const ok = c.meets && c.trend === 'identical' ? '一致' : c.meets ? '合格' : '未達';
                if (/NaN|undefined|Infinity/.test(row.innerText) || row.cells[1].innerText !== ok ||
                    row.cells[6].innerText !== r.passed+' / 22' || read(7) !== total || read(8) !== rejects ||
                    row.classList.contains('current') !== (key === document.getElementById('route').value)) return false;
                const values = c.mismatches || [c.coarse_norm,c.fine_norm];
                for (const [i,v] of [...values,c.observed_order,c.cosine].entries()) {
                  const observed = number(i+2);
                  if (v == null ? observed !== null : observed === null ||
                      Math.abs(observed-v) > (i<2 ? 5.01e-4*Math.abs(v) : 5.01e-5*Math.max(1,Math.abs(v)))) return false;
                }
                seen.add(key);
              }
              return seen.size === rows.length;
            }""",
                field,
            )
            assert check, (route, field)
            tests += 1
            if "mismatches" in r["common"]:
                assert page.locator("#detail tbody tr").count() == 7
            else:
                stages = page.evaluate("""() => Array.from({length:7},(_,i)=>{
                  document.querySelector('[data-i="'+i+'"]').click();
                  const text=document.getElementById('detail').innerText;
                  if(/NaN|undefined|Infinity/.test(text)) throw Error('invalid value');
                  return [document.querySelector('[data-i="'+i+'"]').getAttribute('aria-pressed'),
                    document.querySelectorAll('#detail .graph').length,
                    document.querySelectorAll('#peak table').length]
                })""")
                for seen, s in zip(stages, r["stages"], strict=True):
                    assert seen == [
                        "true",
                        int(bool(s["blocks"])),
                        int(bool(s["peak"])),
                    ], (field, seen)
                tests += len(stages)
            tests += 1
        page.locator('button[data-filter="failed"]').click()
        assert page.locator("#fields tr").count() == 22 - info["passed"]
        page.locator('button[data-filter="changed"]').click()
        assert page.locator("#fields tr").count() == sum(
            f["previous"]["meets"] != f["common"]["meets"]
            for f in info["fields"].values()
        )
        page.locator('button[data-filter="all"]').click()
        assert page.locator("#fields tr").count() == 22
        tests += 3
    page.locator('[data-field="plastic_slip"] button').click()
    for key in keys:
        page.locator(f'#compare button[data-route="{key}"]').click()
        assert selected.input_value() == key
        assert (
            page.locator("#fields .selected").get_attribute("data-field")
            == "plastic_slip"
        )
        assert (
            page.locator("#compare .current button").get_attribute("data-route") == key
        )
        tests += 1
    page.set_viewport_size(dict(width=390, height=840))
    selected.select_option("original")
    page.locator('[data-field="plastic_slip"] button').click()
    page.locator('[data-i="6"]').click()
    page.locator("details summary").click()
    if screens:
        page.screenshot(path=str(screens / "mobile.png"), full_page=True)
    for width in (320, 375, 390, 720, 1001, 1420):
        page.set_viewport_size(dict(width=width, height=800))
        assert page.evaluate(
            "document.documentElement.scrollWidth<=window.innerWidth"
        ), width
        tests += 1
    assert not errors, errors[:3]
    context.close()
    return tests


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("view", type=Path)
    parser.add_argument("--browser", type=Path)
    parser.add_argument("--screens", type=Path)
    args = parser.parse_args()
    if args.screens:
        args.screens.mkdir(parents=True)
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(
            headless=True, executable_path=args.browser
        )
        print(
            "field, stage, filter and width checks",
            exercise(browser, args.view, args.screens),
        )
        browser.close()
