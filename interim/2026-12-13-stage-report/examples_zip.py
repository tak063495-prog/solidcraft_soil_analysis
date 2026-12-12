"""Package only the five audited sample reports for offline reading."""

import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

CASES = [
    (
        "掘削",
        "excavation",
        "上層の掘削",
        "上載荷重を除いて上層を掘削。断面と測線 2 本で変位を確認できます。",
    ),
    (
        "接触面",
        "interface",
        "接触面と修正 Cam Clay",
        "開離と再接触を経てせん断を反転。接触圧と地盤の降伏面を同じ工程で追えます。",
    ),
    (
        "浸透流",
        "seepage",
        "浸透流と繰返しせん断",
        "水圧を変えてせん断し、最後に静水圧へ戻します。全応力と有効応力を比較できます。",
    ),
    (
        "湿潤柱",
        "wet",
        "湿潤柱の開離と滑り",
        "滑りの分布を接触面で調べ、測線 2 本で周囲の変位を比較できます。",
    ),
    (
        "柱",
        "column",
        "修正 Cam Clay の小型例",
        "再載荷と除荷の 3 工程。積分点を選んで応力経路と降伏面を見比べられます。",
    ),
]
HEADER = """<!DOCTYPE html>
<html lang="ja"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'">
<title>施工解析の実例 | SolidCraft</title>
<style>
*{box-sizing:border-box}
body{color:#193343;background:#f2f5f7;font:16px/1.65 'Yu Gothic UI',Meiryo,sans-serif;margin:0;font-variant-numeric:tabular-nums}
header{background:#153443;color:white;padding:32px 0}
header div,main{width:min(960px,92%);margin:auto}
h1{font-size:clamp(24px,4vw,34px);letter-spacing:.04em;margin:.3em 0}
strong{color:#8ee2cc;letter-spacing:.12em}
h2,p{margin:0}
h2{font-size:19px;color:#00675f}
p,small{font-size:14px}
main{padding:20px 0 36px}
a{display:grid;grid-template-columns: minmax(0,1fr) 165px 92px;align-items:center;gap:16px;color:inherit;text-decoration:none;background:white;border:1px solid #d5e0e5;padding:18px 22px;margin:0 0 12px;border-radius:9px}
a:hover,a:focus-visible{outline:2px solid #008373;background:#f6fffc}
a p{color:#465c69;margin-top:4px}
b{display:block;font-size:18px}
span{font-size:14px;display:block;text-align:right;color:#00675f;font-weight:bold}
aside{font-size:13px;margin:20px 0 10px;color:#455d6b}
svg{display:block;width:160px;height:50px}
@media(max-width:650px){a{grid-template-columns:minmax(0,1fr) 78px;padding:15px;gap:10px}a div:first-child{grid-column:1/-1}}
</style></head>
<body><header><div><strong>SolidCraft　/　3D 地盤 FEM</strong><h1>施工解析の実例</h1>
<p>施工例を選び、工程表の点や行を押すと、選択した工程を断面図や応力経路でも確認できます。</p></div></header>
<main>
"""
FOOTER = """<aside>図は各工程末の有効節点での最大変位量を工程順に結んだものです。縦軸は例ごとに異なり、下端が 0、表示値が全工程末での最大です。横軸の間隔は時間を表しません。例題の計算結果で、実地盤の評価に必要な検証は含みません。</aside>
</main></body></html>
"""


def sparkline(values):
    top = max(values) or 1
    xy = [
        (5 + i * 150 / (len(values) - 1), 45 - 40 * v / top)
        for i, v in enumerate(values)
    ]
    line = " ".join(f"{x:.2f},{y:.2f}" for x, y in xy)
    dots = "".join(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3.2"/>' for x, y in xy)
    return (
        f'<svg viewBox="0 0 160 50" fill="#00776d" aria-hidden="true">'
        '<path d="M5 45H155" stroke="#c8d9df"/>'
        f'<polyline points="{line}" fill="none" stroke="#00776d" stroke-width="2"/>{dots}</svg>'
    )


def assemble(folder):
    audit = json.loads(Path(__file__).with_name("audit.json").read_bytes())
    reports = {}
    links = []
    for stem, slug, title, note in CASES:
        data = (folder / (stem + ".html")).read_bytes()
        if hashlib.sha256(data).hexdigest() != audit[stem]["report_sha256"]:
            raise ValueError(f"unverified sample {stem}")
        name = slug + ".html"
        reports[name] = data
        block = data.decode().split('<script id="report" type="application/json">')[1]
        model = json.loads(block.split("</script>", 1)[0])
        values = [f["max_total_norm_mm"] for f in model["frames"]]
        links.append(
            f'<a href="{name}"><div><h2>{title}</h2><p>{note}</p></div>'
            f"<div>{sparkline(values)}<small>最大変位量</small><b>{max(values):.4g} mm</b></div>"
            f"<span>{len(values)} 工程<br>開く →</span></a>"
        )
    return {"index.html": (HEADER + "\n".join(links) + FOOTER).encode(), **reports}


def write_zip(folder, path):
    items = assemble(folder)
    with ZipFile(path, "x", compression=ZIP_DEFLATED) as archive:
        for name, data in items.items():
            info = ZipInfo(name, (2026, 12, 13, 0, 0, 0))
            info.create_system = 0
            archive.writestr(info, data, compress_type=ZIP_DEFLATED)
    with ZipFile(path) as archive:
        if archive.namelist() != list(items) or any(
            archive.read(k) != v for k, v in items.items()
        ):
            raise ValueError("archive mismatch")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("archive", type=Path)
    args = cli.parse_args()
    write_zip(args.folder, args.archive)
