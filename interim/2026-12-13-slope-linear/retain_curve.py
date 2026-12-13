"""Compare the two first attempts and account for work on the subsequent cutback."""

import argparse
import gzip
import json
import math
from pathlib import Path

from compare import canonical, load, require
from paths import progress
from retain import REFERENCE
from retain_audit import summarize
from retain_next import END, START, compare


def archived(path):
    return [json.loads(row) for row in gzip.decompress(path.read_bytes()).splitlines()]


def cutback(events):
    rows, last = summarize(events, START)
    require(
        last == END
        and len(rows) == 2
        and all(r["verdict"] == "ok" for r in rows)
        and rows[0]["target"] == (START + END) / 2,
        "unexpected half increments",
    )
    return rows


def following(job, reference):
    binding, status = progress.diag.job_header(job)
    require(
        binding["identity"] == REFERENCE["identity"]
        and status["job_id"] == REFERENCE["job_id"],
        "unexpected reference job",
    )
    data = list(progress.diag.job_events(job, status, {}, published_prefix=True))
    i = next(
        i + 1
        for i, e in enumerate(data)
        if e["kind"] == "accepted" and e["stage_index"] == 0 and e["progress"] == START
    )
    require(data[i : i + len(reference)] == reference, "different rejected trial")
    i += len(reference)
    j = next(
        j + 1
        for j, e in enumerate(data[i:], i)
        if e["kind"] == "accepted" and e["stage_index"] == 0 and e["progress"] == END
    )
    cutback(data[i:j])
    return data[i:j]


def points(records):
    cost = 0
    samples = []
    for event in records:
        if event["kind"] == "linear_solved":
            cost += event["linear_solve"]["iterations"]
        if event["kind"] == "newton":
            require(event["newton_iteration"] == len(samples), "multiple Newton sweeps")
            samples.append((cost, event["relative_force_residual"]))
    return samples


def render(folder):
    reference = archived(folder / "reference.jsonl.gz")
    trial = archived(folder / "candidate.jsonl.gz")
    summary = compare(reference, trial)
    require(
        summary == load(folder / "summary.json") and summary["accepted_full_increment"],
        "invalid direct comparison",
    )
    halves = cutback(archived(folder / "halves.jsonl.gz"))
    direct = summary["candidate"][0]
    original = summary["baseline"]
    cost = sum(r["linear"] for r in halves)
    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 488" role="img" aria-labelledby="title description">',
        '<title id="title">分割変更時の変位の扱いと、力の残差比</title>',
        '<desc id="description">96.2890625% から 96.484375% への最初の試行。変更前は Newton 35 回後も許容値を超過。保持を許すと 17 回で受理。</desc>',
        '<rect width="900" height="488" rx="12" fill="#f4f8f8"/>',
        '<g fill="#153845" font-size="14" font-family="Yu Gothic UI, Meiryo, sans-serif">',
        '<text x="32" y="37" font-size="20" font-weight="700">同じ保存点からの最初の試行</text>',
        '<text x="867" y="36" text-anchor="end">初期釣合い　96.2890625% → 96.484375%</text>',
        '<text x="32" y="76">相対力残差</text>',
        '<text x="810" y="76" fill="#944725" text-anchor="end">● 初期変位に戻す</text>',
        '<text x="617" y="76" fill="#00685f" text-anchor="end">● 保持を許す</text>',
        '<rect x="85" y="92" width="765" height="272" fill="white"/>',
    ]

    def x(work):
        require(0 <= work <= 40000, "work out of range")
        return 85 + 765 * work / 40000

    def y(value):
        require(1e-10 <= value <= 1e-2, "residual out of range")
        return 92 + 34 * (-2 - math.log10(value))

    for exp in range(2, 11):
        top = y(10 ** (-exp))
        style = (
            'stroke="#912f50" stroke-dasharray="6 4"'
            if exp == 8
            else 'stroke="#dfe7eb"'
        )
        lines += [
            f'<line x1="85" y1="{top}" x2="850" y2="{top}" {style}/>',
            f'<text x="74" y="{top + 5}" text-anchor="end">1e−{exp}</text>',
        ]
    lines.append('<text x="97" y="290" fill="#912f50">許容値</text>')
    for work in range(0, 40001, 10000):
        lines.append(
            f'<text x="{x(work)}" y="387" text-anchor="middle">{work:,}</text>'
        )
    lines.append(
        '<text x="465" y="413" text-anchor="middle">それまでの GMRES 反復数（回）</text>'
    )
    for data, color, summary_row, tag in (
        (reference, "#944725", original, "棄却"),
        (trial, "#00685f", direct, "受理"),
    ):
        samples = points(data)
        require(
            samples[-1] == (summary_row["linear"], summary_row["force"]),
            "different endpoint",
        )
        path = " ".join(f"{x(n):.2f},{y(f):.2f}" for n, f in samples)
        lines.append(
            f'<polyline points="{path}" fill="none" stroke="{color}" stroke-width="2.2"/>'
        )
        for i, (n, f) in enumerate(samples):
            lines.append(
                f'<circle cx="{x(n):.2f}" cy="{y(f):.2f}" r="3.1" fill="{color}"><title>Newton {i}　GMRES {n:,}　残差比 {f:.6g}</title></circle>'
            )
        work, residual = samples[-1]
        lines.append(
            f'<text x="{x(work) - 10:.1f}" y="{y(residual) - 10:.1f}" font-weight="bold" text-anchor="end" fill="{color}">{tag}　{work:,} 回</text>'
        )
    lines += [
        f'<text x="32" y="449">棄却後に 2 回の半刻みで同じ荷重まで進むと、追加の GMRES 反復は {cost:,} 回、棄却分と合わせて {cost + original["linear"]:,} 回。</text>',
        '<text x="32" y="472">この図の横軸には棄却後の半刻みを含めていません。材料状態は荷重経路に依存します。</text>',
        "</g></svg>",
    ]
    return ("\n".join(lines) + "\n").encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    folder = args.folder
    raw = following(args.job, archived(folder / "reference.jsonl.gz"))
    path = folder / "halves.jsonl.gz"
    chart = folder / "force.svg"
    if args.check:
        require(
            archived(path) == raw and chart.read_bytes() == render(folder),
            "changed exhibit",
        )
    else:
        with path.open("xb") as stream:
            stream.write(
                gzip.compress(b"".join(canonical(row) + b"\n" for row in raw), mtime=0)
            )
        with chart.open("xb") as stream:
            stream.write(render(folder))
    print(cutback(raw))
