"""Draw the measured xy2 comparison using only the checked progress records."""

import json
import math
import sys
from pathlib import Path
from xml.etree import ElementTree as ET

from measure import HERE, summarize


def chart():
    ref = HERE.parent / "xy2-cutback.json"
    doc = summarize(HERE, ref)
    if doc != json.loads((HERE / "comparison.json").read_bytes()):
        raise ValueError("stale measurements")
    svg = ET.Element(
        "svg",
        xmlns="http://www.w3.org/2000/svg",
        viewBox="0 0 940 435",
        width="940",
        height="435",
        role="img",
        **{"aria-labelledby": "title desc"},
    )
    ET.SubElement(
        svg, "title", id="title"
    ).text = "4,800要素斜面の同一試行における材料力残差"
    ET.SubElement(
        svg, "desc", id="desc"
    ).text = "同一の親状態に対して接線の中央差分幅だけを変えた比較。値は下の表に示す。"
    ink = "#18374a"
    grey = "#526574"

    def line(x1, y1, x2, y2, stroke="#dce5ea", width="1", dash="none"):
        ET.SubElement(
            svg,
            "line",
            x1=str(x1),
            y1=str(y1),
            x2=str(x2),
            y2=str(y2),
            stroke=stroke,
            **{"stroke-width": width, "stroke-dasharray": dash},
        )

    def label(x, y, content, size=14, color=grey, anchor="start", weight="normal"):
        ET.SubElement(
            svg,
            "text",
            x=str(x),
            y=str(y),
            fill=color,
            **{
                "font-size": str(size),
                "text-anchor": anchor,
                "font-family": "sans-serif",
                "font-weight": weight,
            },
        ).text = content

    ET.SubElement(svg, "rect", width="940", height="435", fill="#f9fbfc", rx="12")
    label(29, 34, "初期釣合いの最後の棄却試行を再計算", 21, ink, weight="bold")
    label(29, 60, "相対力残差（対数）　　増分幅 1/4096　　自由度 19,320")
    x = lambda k: 78 + 18 * k
    y = lambda z: 88 + 39 * (-3 - z)
    for k in range(0, 36, 5):
        line(x(k), y(-3), x(k), y(-10))
        label(x(k), 387, str(k), anchor="middle")
    for z in range(-3, -11, -1):
        line(x(0), y(z), x(35), y(z))
        label(68, y(z) + 5, f"1e{z}", anchor="end")
    label(393, 417, "Newton 反復番号", 15, ink, "middle")
    limit = json.loads(ref.read_bytes())["settings"]["relative_force_tolerance"]
    line(x(0), y(math.log10(limit)), x(35), y(math.log10(limit)), ink, "1.6", "6 4")
    label(701, y(math.log10(limit)) - 7, "許容値", 13, ink, "end")
    label(745, 88, "中央差分幅と最終残差", 15, ink, weight="bold")
    for i, (mode, color, dash) in enumerate(
        [("h7", "#ad4621", "none"), ("h8", "#4156b2", "7 3"), ("h9", "#007664", "3 2")]
    ):
        record = doc["rows"][mode]
        values = [
            r["relative_force_residual"]
            for r in map(
                json.loads, (HERE / (mode + ".jsonl")).read_bytes().splitlines()
            )
            if r["kind"] == "newton"
        ]
        if not all(1e-10 <= v <= 1e-3 for v in values):
            raise ValueError("plot scale does not contain data")
        points = [(x(j), y(math.log10(v))) for j, v in enumerate(values)]
        ET.SubElement(
            svg,
            "polyline",
            points=" ".join(f"{a},{b:.3f}" for a, b in points),
            fill="none",
            stroke=color,
            **{"stroke-width": "2.6", "stroke-dasharray": dash},
        )
        a, b = points[-1]
        ET.SubElement(
            svg, "circle", cx=str(a), cy=str(b), r="4.8", fill=color, stroke="white"
        )
        top = 119 + 91 * i
        line(745, top, 775, top, color, "3", dash)
        label(
            785,
            top + 5,
            format(record["tangent_perturbation"], ".0e"),
            16,
            color,
            weight="bold",
        )
        label(745, top + 29, format(values[-1], ".5e"), 16, ink)
        label(
            745,
            top + 51,
            str(len(values) - 1) + "回　" + ("受理" if record["accepted"] else "棄却"),
            14,
            color,
        )
    return ET.tostring(svg, encoding="unicode") + "\n"


if __name__ == "__main__":
    with Path(sys.argv[1]).open("x", encoding="utf8", newline="\n") as output:
        output.write(chart())
