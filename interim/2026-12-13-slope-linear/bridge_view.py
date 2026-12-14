"""Show the r500 source and accepted branch snapshots at the same physical scale."""

import argparse
import sys
from pathlib import Path

import numpy as np
from bridge_audit import ARCHIVE, ORIGIN, REFERENCE, H, inspect, read_evidence
from bridge_balance import confirm, mechanics
from bridge_step import checked
from compare import load, require
from experiment import ROOT, replay
from late_switch import STREAM
from step_directions import mapping

sys.path.insert(0, str(ROOT / "scripts"))
import slope_section as section

PAGE = ARCHIVE / "index.html"


def completed_run(file, cp):
    from bridge_hold_record import EVIDENCE
    from bridge_hold_record import inspect as check_replay

    verified = check_replay(EVIDENCE, 4096)
    receipt = load(EVIDENCE / "4096.json")
    require(replay.sha(file) == verified["result"], "unverified hold result")
    run = load(file)
    g = run["geostatic"]
    endpoint = cp["run"]["geostatic"]
    require(
        verified["recomputed"]["identity"] == run["provenance"]
        and run["complete"]
        and g["complete"]
        and endpoint["complete"]
        and len(run["frames"]) == 2
        and len(run["attempts"]) == 1
        and run["attempts"][0]["accepted"]
        and run["attempts"][0]["stage"] == "retain_full_gravity_state"
        and all(
            g.get(k) == endpoint.get(k)
            for k in (
                "initial_holding_load_kn",
                "seed",
                "last_committed",
                "progress",
                "attempts",
                "maximum_absolute_engineering_strain_from_seed",
                "final_relative_physical_force_residual",
            )
        )
        and cp["run"]["frames"][0]["state"] == run["frames"][0]["state"],
        "replayed hold differs from the accepted initialization",
    )
    return run, {
        "generation": "final",
        "result_sha256": verified["result"],
        "progress_sha256": receipt["trace"],
        "accepted": sum(a["accepted"] for a in g["attempts"]),
    }


def collect(lab, root, layout, through, selected, held=None):
    require(
        4069 <= through <= 4096
        and (through == 4096) == (held is not None)
        and selected
        and selected[0] == 4069
        and selected[-1] == through
        and selected == sorted(set(selected)),
        "increasing selected steps including first and last",
    )
    build = load(ARCHIVE / "build.json")
    mesh = lab / "mesh.json"
    require(
        replay.sha(mesh) == REFERENCE["files_sha256"]["mesh.json"]
        and replay.sha(lab / "incomplete.json") == ORIGIN,
        "wrong source",
    )
    grid = load(mesh)
    coords = tuple(mapping(layout, grid))
    result = section.Sections(mesh)
    job = {"job_id": REFERENCE["job_id"], "binding": {"checkpoint_interval": 1}}
    original = load(lab / "incomplete.json")
    result.add(
        job,
        {
            "generation": "stopped",
            "accepted": 94,
            "result_sha256": ORIGIN,
            "progress_sha256": STREAM,
        },
        original,
    )
    rejected = result.previous["attempts"][-1]
    result.previous["attempts"] = result.previous["attempts"][:-1]
    result.previous["generation"] = 94
    summary = result.frames[0]["summary"]
    summary["generation"] = 4068
    summary["strain_max"] = original["geostatic"][
        "maximum_absolute_engineering_strain_from_seed"
    ]
    calc = mechanics(section, grid, coords, original)
    confirm(original["geostatic"], *calc)
    summary["assembled_ratio"], summary["assembled_peak"] = calc
    del original
    previous = None
    for i in range(4069, through + 1):
        path = ARCHIVE / str(i)
        log, raw = read_evidence(path)
        r = inspect(i, log, raw, previous, build)
        require(r == load(path / "summary.json"), "changed branch evidence")
        if i == 4069:
            require(log[0]["original_rejection"] == rejected, "changed fork boundary")
        previous = r
        if i not in selected:
            continue
        sealed = r["sealed"]
        file = root / str(i) / "checkpoint.json"
        require(replay.sha(file) == sealed["file"], "different checkpoint")
        cp = load(file)
        run = cp["run"]
        geo = run["geostatic"]
        require(
            cp["schema"] == "soil-fem-checkpoint/1"
            and cp["identity"] == run["provenance"] == sealed["identity"]
            and cp["run_sha256"] == sealed["run"]
            and geo["next_increment"] == H
            and geo["progress"] == i * H
            and geo["attempts"][-1] == sealed["attempt"]
            and geo["maximum_absolute_engineering_strain_from_seed"]
            == sealed["strain"],
            "wrong sealed history",
        )
        u = np.asarray(geo["last_committed"]["displacement_m"])
        require(
            np.array_equal(u[coords], checked(raw)), "changed accepted displacement"
        )
        if i == 4096:
            run, meta = completed_run(held, cp)
        else:
            meta = {
                "generation": sealed["accepted"],
                "checkpoint_sha256": sealed["file"],
                "run_sha256": sealed["run"],
            }
        result.add(job, meta, run)
        summary = result.frames[-1]["summary"]
        if i == 4096:
            summary["checkpoint_sha256"] = sealed["file"]
            summary["run_sha256"] = sealed["run"]
            summary["hold_solver"] = run["provenance"]["solver_binary_sha256"]
        summary["generation"] = i
        summary["strain_max"] = sealed["strain"]
        calc = mechanics(section, grid, coords, run)
        confirm(geo, *calc)
        summary["assembled_ratio"], summary["assembled_peak"] = calc
        print(i, summary["residual"], summary["displacement"]["norm_mm"], flush=True)
        del geo, run, cp
    data = result.data()
    data["info"].update(schema="solidcraft-griffiths-branch/1", solver=build["binary"])
    return data


def render(data):
    page = section.render(data)
    replacements = (
        ("斜面の初期釣合い", "Griffiths 斜面の初期釣合い"),
        ("計算途中の保存値　精度判定は保留", "別系列での再開　精度判定は保留"),
        (
            "<main>",
            """<main>
<div class="row spread controls">
<div><b id="step"></b><div id="balance"></div></div>
<a href="../equilibrium.html" style="color:#006f65">予測と力残差比を比較</a>
<button id="csv" type="button">表示した時点を CSV 保存</button>
</div>
<p class="note" style="margin:10px 0 14px">4,068 は元の計算の停止位置です。4,069 以降は停止直前から変位予測を変え、同じ荷重幅と基準で再計算しました。元の最後の棄却は別系列の集計には入りません。全重力時の変位精度は未確認です。</p>""",
        ),
        ("<th>世代</th>", "<th>荷重 / 4,096</th>"),
        ('"第 "+s.generation+" 世代', 's.generation.toLocaleString("en-US")+" / 4,096'),
        ('"ジョブ　"+info.job_id', '"元ジョブ　"+info.job_id'),
        (
            "function selectFrame(i)",
            """tag($("hashes"),"code","別系列の実行ファイル　SHA-256　"+info.solver);
$("csv").onclick=()=>{
 const list=["step,progress,accepted,rejected,relative_force_residual,max_displacement_mm,max_equivalent_plastic_strain,max_engineering_strain,reassembled_relative_residual,reconstructed_max_strain,sha256"];
 for(const {summary:s} of frames)list.push([s.generation,s.progress,s.accepted,s.rejected,s.residual,s.displacement.norm_mm,s.peak.value,s.strain_max,s.assembled_ratio,s.assembled_peak,s.sha256].join(","));
 const url=URL.createObjectURL(new Blob([list.join("\\r\\n")+"\\r\\n"],{type:"text/csv"}));
 const a=document.createElement("a");a.href=url;a.download="Griffiths_checkpoints.csv";a.click();
 setTimeout(()=>URL.revokeObjectURL(url),1000);
};
function selectFrame(i)""",
        ),
        (
            ' $("where").textContent=',
            """ $("step").textContent=(s.generation===4068?"元の停止位置　":"確認済みの保存位置　")+s.generation.toLocaleString("en-US")+" / 4,096　"+pct(s.progress);
 $("balance").textContent="力残差比 "+s.residual.toExponential(4)+"（基準 1.0e-8）　最大ひずみ "+s.strain_max.toPrecision(5)+"（上限 0.05）";
 $("where").textContent=""",
        ),
    )
    for old, new in replacements:
        require(old in page, "changed section template")
        page = page.replace(old, new)
    last = data["frames"][-1]["summary"]
    if last["generation"] == 4096:
        page = page.replace(
            "別系列での再開　精度判定は保留", "別系列で全重力の保持を確認"
        )
        page = page.replace(
            "全重力時の変位精度は未確認です。",
            '4,096 は同じ初期釣合いを再計算し、保持工程まで検査した結果です。<a href="../held-nodes.html">661 節点で基準変位と奥行き方向の差を確認</a>。',
        )
        page = page.replace(
            "function selectFrame(i)",
            'tag($("hashes"),"code","保持工程用の実行ファイル　SHA-256　"+frames.at(-1).summary.hold_solver);function selectFrame(i)',
        )
    return page.encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("lab", "root", "layout"):
        cli.add_argument(key, type=Path)
    cli.add_argument("selected", nargs="+", type=int)
    cli.add_argument("--output", type=Path, default=PAGE)
    cli.add_argument("--held", type=Path, help="verified held result for step 4096")
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    content = render(
        collect(
            args.lab,
            args.root,
            args.layout,
            args.selected[-1],
            args.selected,
            args.held,
        )
    )
    if args.check:
        require(content == args.output.read_bytes(), "changed sections")
    else:
        with args.output.open("xb") as stream:
            stream.write(content)
