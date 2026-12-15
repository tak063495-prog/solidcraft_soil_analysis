"""Build a local inspection page only from separately audited path summaries."""

import argparse
import csv
import hashlib
import json
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
LABELS = {
    "nc-101": "1.0.1 比較用",
    "nc-narrow": "ひずみ上限 0.02",
    "nc-fast": "上限 0.05 ＋ 座標補正",
    "nc-polish": "上限 0.02 ＋ 座標補正",
    "nc-recheck": "上限 0.02 ＋ 座標補正 ＋ 候補再評価",
    "nc-checked": "上限 0.02 ＋ 2種類の残差で追加補正",
    "nc-combined": "上限 0.02 ＋ 候補再評価と追加補正",
}
MODES = {"opening": "開離時のみ", "boundary": "全載荷工程", "balanced": "中間設定"}


def read(path):
    return json.loads(path.read_bytes())


def history(root, name):
    report = read(HERE / f"{name}.json")
    raw = (root / name / "progress.jsonl").read_bytes()
    if hashlib.sha256(raw).hexdigest() != report["progress_sha256"]:
        raise ValueError("different progress history")
    steps = []
    current = 0.0
    for line in raw.splitlines():
        e = json.loads(line)["progress"]
        if e["stage_index"] != 3:
            continue
        if e["kind"] == "attempt_started":
            width = e["progress"] - current
            iterations = partitions = 0
            force = None
        elif e["kind"] == "newton":
            iterations = e["newton_iteration"]
            partitions = max(partitions, e["maximum_material_partitions"] or 0)
            force = e["relative_force_residual"]
        elif e["kind"] in ("accepted", "rejected"):
            accepted = e["kind"] == "accepted"
            if accepted:
                current = e["progress"]
            steps.append(
                [
                    len(steps) + 1,
                    e["progress"],
                    width,
                    accepted,
                    iterations,
                    partitions,
                    e["relative_force_residual"] if accepted else force,
                    e["reason"],
                ]
            )
    stage = report["stages"][-1]
    if (
        current != stage["progress"]
        or len(steps) != stage["accepted"] + stage["rejected"]
    ):
        raise ValueError("inconsistent attempts")
    return {"label": LABELS[name], "audit": report, "attempts": steps}


def contact(mode):
    data = read(HERE / f"c01-{mode}.json")
    return {"label": MODES[mode], **data}


def package_inputs(root, output, nc, cases, slope):
    """Ship the solver separately from the existing 1.0.1 catalogue."""
    from contact import GROUND, MESH, configuration
    from nc_path import digest

    exe = root / "checked.exe"
    if digest(exe) != nc[-1]["audit"]["binding"]["solver_binary_sha256"]:
        raise ValueError("different solver")
    shutil.copyfile(exe, output / "soil-fem-3d.exe")
    dest = output / "Griffiths"
    dest.mkdir()
    for name, stamp in slope["sha256"].items():
        src = root / "Griffiths" / name
        if digest(src) != stamp:
            raise ValueError("slope input changed")
        shutil.copyfile(src, dest / name)
    dest = output / "NC-01"
    dest.mkdir()
    for k, d in zip(LABELS, nc, strict=True):
        job = root / k
        info = read(job / "job.json")
        if info["job_id"] != d["audit"]["job_id"]:
            raise ValueError("different NC job")
        for name in ("mesh.json", "ground.json", "case.json"):
            src = job / "inputs" / name
            if digest(src) != info["binding"]["files_sha256"]["inputs/" + name]:
                raise ValueError("different NC inputs")
            target = dest / (k + ".json" if name == "case.json" else name)
            if target.exists():
                if digest(target) != digest(src):
                    raise ValueError("NC geometry or material changed")
            else:
                shutil.copyfile(src, target)
    dest = output / "C-01"
    dest.mkdir()
    for key, d in zip(MODES, cases, strict=True):
        for n in (256, 512, 1024):
            src = root / "c01" / key / str(n) / "input.json"
            if digest(src) != d["stamps"][str(n)]["input.json"] or read(
                src
            ) != configuration(n, key):
                raise ValueError("different C-01 path")
            shutil.copyfile(src, dest / f"{key}-{n}.json")
    shutil.copyfile(MESH, dest / "mesh.json")
    shutil.copyfile(GROUND, dest / "ground.json")
    shutil.copyfile(HERE / "USAGE.ja.txt", output / "使い方.txt")


def build(root, output):
    nc = [history(root, k) for k in LABELS]
    cases = [contact(k) for k in MODES]
    slope = read(HERE / "griffiths.json")
    path = HERE.parent / "2026-12-12-contact-trace/contact-travel/chain-853.json"
    chain = read(path)
    prior = path.with_name("refined-852.json")
    if (
        chain["step"] != 853
        or set(chain["sides"]) != {"plus", "minus"}
        or chain["prior"] != hashlib.sha256(prior.read_bytes()).hexdigest()
        or chain["prior"]
        != "38d5a6d172fd2d2182f2db08224136d4ef0046a69c5cc34550be5a552d1af261"
        or any(
            r["saved"]["lower"] <= 10**8
            or r["after"]["upper"] >= 10**8
            or r["after"]["status"] != "below"
            for r in chain["sides"].values()
        )
    ):
        raise ValueError("incomplete C-02")
    sides = [
        {
            "side": k,
            "original": r["saved"]["lower"] / 1e8,
            "upper": r["after"]["upper"] / 1e8,
            "status": r["after"]["status"],
        }
        for k, r in chain["sides"].items()
    ]
    payload = json.dumps(
        {"nc": nc, "contact": cases, "slope": slope, "slip": sides},
        ensure_ascii=False,
        allow_nan=False,
        separators=(",", ":"),
    )
    html = (HERE / "precision.template.html").read_text(encoding="utf8")
    if html.count("__DATA__") != 1:
        raise ValueError("invalid page")
    output.mkdir()
    package_inputs(root, output, nc, cases, slope)
    (output / "index.html").write_text(
        html.replace("__DATA__", payload.replace("<", r"\u003c")), encoding="utf8"
    )
    with (output / "NC-01.csv").open("x", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "条件",
                "試行",
                "目標撤去率",
                "増分幅",
                "受理",
                "反復",
                "最大分割数",
                "最終観測力残差",
                "理由",
            ]
        )
        for series in nc:
            writer.writerows([[series["label"], *row] for row in series["attempts"]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    build(args.root, args.output)
