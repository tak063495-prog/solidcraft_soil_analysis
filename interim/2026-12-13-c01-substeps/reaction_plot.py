"""Render the recontact norms and signed contributions from preserved measurements."""

import argparse
import math
from html import escape
from pathlib import Path

from reaction import HERE, read, require


def render(data):
    rows = data["studies"]
    first, full = (data["split"][k] for k in ("first", "full"))
    require((first, full) == (231, 235), "different closing interval")
    ink, muted, blue, red = "#172f47", "#466078", "#006b70", "#b3441a"
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 940 644" role="img" aria-labelledby="title desc">',
        '<title id="title">C-01 再接触工程の反力と水準間の差</title>',
        '<desc id="desc">全点が閉じた後に差が最大となる。最小刻みを四分の一にした場合の二乗和の差は再接触工程全体で負に転じる。</desc>',
        '<rect width="940" height="644" rx="10" fill="#f8fafb"/>',
        '<g font-family="Segoe UI, Meiryo, sans-serif">',
    ]

    def text(x, y, content, size=15, color=ink, anchor="start", weight=400):
        out.append(
            f'<text x="{x:.2f}" y="{y:.2f}" fill="{color}" text-anchor="{anchor}" font-size="{size}" font-weight="{weight}">{escape(content)}</text>'
        )

    def line(a, b, c, d, color="#c9d5dc", width=1):
        out.append(
            f'<path d="M{a:.2f} {b:.2f}L{c:.2f} {d:.2f}" stroke="{color}" stroke-width="{width}"/>'
        )

    def x(k):
        return 75 + 31.7 * (k - 230)

    def y(value):
        return 330 - 66 * value

    text(34, 40, "再接触時の反力差は、全点が閉じた後に最大となる", 24, weight=700)
    text(34, 73, "最小刻み 1/4 での反力差のノルム (mN)", 16, muted)
    for offset, color, label in [
        (542, blue, "N256 と 512"),
        (727, red, "N512 と 1,024"),
    ]:
        line(offset, 67, offset + 29, 67, color, 3)
        text(offset + 38, 73, label, 16, color, weight=600)
    out.append(
        f'<rect x="{x(first - 0.5):.2f}" y="93" width="{x(full + 0.5) - x(first - 0.5):.2f}" height="237" fill="#dce9f2"/>'
    )
    text(x(233), 115, "10 → 32 点が接触", 14, ink, "middle", 600)
    text(x(245.5), 115, "全 32 点が接触した後", 14, muted, "middle")
    for v in [0, 1, 2, 3]:
        line(x(230), y(v), x(256), y(v))
        text(58, y(v) + 5, str(v), 14, muted, "end")
    for k in [230, 232, 235, 238, 241, 244, 247, 250, 253, 256]:
        text(x(k), 352, str(k), 14, muted, "middle")
    for color, pair in [(blue, "coarse"), (red, "fine")]:
        series = rows["quarter"]["pairs"][pair]
        data_points = [math.sqrt(v) * 1e6 for v in series["grid_kn2"]]
        require(len(data_points) == 256 and max(data_points) <= 3, "plot scale")
        coords = " ".join(
            f"{x(k):.2f},{y(data_points[k - 1]):.2f}" for k in range(230, 257)
        )
        out.append(
            f'<polyline points="{coords}" stroke="{color}" stroke-width="3.3" fill="none" stroke-linejoin="round"/>'
        )
        peak = series["peak_grid"]
        value = data_points[peak - 1]
        out.append(
            f'<circle cx="{x(peak):.2f}" cy="{y(value):.2f}" r="5" fill="{color}"/>'
        )
        text(x(peak), y(value) - 12, f"{value:.3f}", 15, color, "middle", 700)
    text(
        470,
        381,
        "再接触工程の共通座標番号（全 256 点の末尾を表示）",
        15,
        muted,
        "middle",
    )
    line(32, 405, 908, 405)
    text(
        34,
        440,
        "粗い 2 水準の二乗和から細かい 2 水準の二乗和を引いた値 (mN²)",
        19,
        weight=700,
    )
    columns = [
        ("open", "1 ～ 230"),
        ("closing", "231 ～ 235"),
        ("closed", "236 ～ 256"),
        ("all", "工程全体"),
    ]
    for i, (key, label) in enumerate(columns):
        pos = 236 + 192 * i
        text(pos, 477, label, 15, muted, "middle")
        for j, name in enumerate(["original", "quarter"]):
            parts = rows[name]["coarse_minus_fine_kn2"]
            val = (sum(parts.values()) if key == "all" else parts[key]) * 1e12
            text(
                pos,
                512 + 36 * j,
                f"{val:+.6f}",
                18,
                (red if val < 0 else blue) if i == 3 else ink,
                "middle",
                700 if i == 3 else 400,
            )
    text(34, 512, "従来", 16)
    text(34, 548, "最小刻み 1/4", 16)
    line(32, 567, 908, 567)
    text(
        34,
        602,
        "全体の値が負になると、細かい 2 水準の差が粗い 2 水準の差を上回る。",
        16,
        ink,
    )
    text(
        34,
        627,
        "前工程の終点は合計に含めない。判定には工程の全 256 座標と方向余弦を使う。",
        14,
        muted,
    )
    return "\n".join([*out, "</g></svg>", ""])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    with args.out.open("x", encoding="utf8", newline="\n") as output:
        output.write(render(read(HERE / "reaction.json")))
