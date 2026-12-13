"""Plot the last three geostatic cutbacks and the audited Newton extension."""

import argparse
from pathlib import Path

from aitken_stop_audit import canonical, load, original, require, verify


def render(folder, extensions=None):
    report = verify(folder)
    require(
        canonical(report) == canonical(load(folder / "summary.json")), "changed report"
    )
    trials = original(folder)
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 840 460" role="img" aria-labelledby="title desc">',
        '<title id="title">最終 3 試行の相対力残差と最小増分の追加診断</title>',
        (
            '<desc id="desc">補正 35 回で 3 試行とも許容値を超過。'
            f"最小増分は追加診断で {report['newton']} 回まで補正し、"
            f"最後の残差は許容値の {report['force_from_35'][-1] * 1e8:.3f} 倍。</desc>"
        ),
        '<rect width="840" height="460" rx="10" fill="#f7fafb"/>',
        '<g font-family="Yu Gothic UI, Meiryo, sans-serif" font-size="15" fill="#132d3f">',
        '<text x="38" y="36" font-size="20" font-weight="700">相対力残差 ÷ 許容値（10⁻⁸）</text>',
        '<text x="805" y="36" text-anchor="end">初期釣合い　72.8515625% からの試行</text>',
        '<rect x="60" y="105" width="720" height="280" fill="#fff"/>',
        '<rect x="330" y="105" width="450" height="280" fill="#edf3fa"/>',
    ]

    def x(i):
        return 60 + 18 * (i - 20)

    def y(ratio):
        require(0 <= ratio <= 10, "residual outside chart range")
        return 385 - 28 * ratio

    for ratio in (0, 1, 2, 4, 6, 8, 10):
        level = y(ratio)
        line = "#1c6750" if ratio == 1 else "#d6e2e9"
        out.append(f'<path d="M60 {level}h720" stroke="{line}"/>')
        out.append(f'<text x="46" y="{level + 5}" text-anchor="end">{ratio}</text>')
    for i in range(20, 61, 5):
        out.append(f'<text x="{x(i)}" y="409" text-anchor="middle">{i}</text>')
    out.extend(
        [
            '<text x="420" y="439" text-anchor="middle">Newton 補正回数</text>',
            '<text x="770" y="377" text-anchor="end" fill="#1c6750">許容値</text>',
            '<path d="M330 105v280" stroke="#688097" stroke-dasharray="5 4"/>',
            '<text x="342" y="129" fill="#395472">35 回の上限を超えた追加診断</text>',
        ]
    )
    curves = [
        [event["relative_force_residual"] for event in trial[1:-1:2]][20:]
        for trial in trials
    ]
    curves[-1] += report["force_from_35"][1:]
    if extensions is not None:
        require(len(extensions) == 2, "expected both larger increments")
        caption = []
        for j, trial in enumerate((*extensions, report)):
            if j < 2:
                require(curves[j][-1] == trial["force_from_35"][0], "wrong curve")
                curves[j] += trial["force_from_35"][1:]
            label = "受理" if trial["accepted"] else "棄却"
            caption.append(f"1/{1024 << j} は {trial['newton']} 回で{label}。")
        out[1] = (
            '<title id="title">最終 3 試行をそれぞれ最大 60 回補正したときの相対力残差</title>'
        )
        out[2] = '<desc id="desc">' + "".join(caption) + "</desc>"
    for j, (values, color, label, style) in enumerate(
        zip(
            curves,
            ("#c25118", "#117869", "#234ca0"),
            ("1/1,024", "1/2,048", "1/4,096（最小増分）"),
            ("3 4", "10 4", "none"),
            strict=True,
        )
    ):
        left = 60 + 225 * j
        out.append(
            f'<path d="M{left} 72h42" stroke="{color}" stroke-width="3" stroke-dasharray="{style}"/>'
        )
        out.append(f'<text x="{left + 52}" y="77" fill="{color}">{label}</text>')
        points = " ".join(f"{x(i)},{y(v * 1e8):.2f}" for i, v in enumerate(values, 20))
        out.append(
            f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="2.6" stroke-dasharray="{style}"/>'
        )
        for idx in sorted({15, len(values) - 1}):
            out.append(
                f'<circle cx="{x(20 + idx)}" cy="{y(values[idx] * 1e8):.2f}" r="4" fill="{color}"/>'
            )
    out.append("</g></svg>")
    return ("\n".join(out) + "\n").encode("utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = args.evidence / "force.svg"
    data = render(args.evidence)
    if args.check:
        require(data == path.read_bytes(), "changed chart")
    else:
        with path.open("xb") as f:
            f.write(data)
