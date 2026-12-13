"""Compare two verified geostatic Griffiths jobs at identical accepted loads."""

import argparse
import copy
import gzip
import hashlib
import re
import sys
import time
from itertools import islice
from pathlib import Path

from aitken import PINS
from compare import canonical, load, require
from experiment import HERE, PREVIOUS, REFERENCE, ROOT, replay

sys.path.insert(0, str(ROOT / "tools"))
import inspect_stage_progress as progress

STAGE = "geostatic_equilibration"
LABELS = ("aitken", "h9")
SECANT_LABELS = ("secant", "h9")
RETAIN_LABELS = ("retain", "secant")
RESTART_LABELS = ("retain300", "retain")
RECHECK_LABELS = ("recheck500", "retain300")
TEMPLATE = HERE / "paths.html"
EVIDENCE = HERE / "paths-evidence"


def baseline():
    require(replay.sha(REFERENCE) == PINS["record"], "changed failed trial record")
    data = load(REFERENCE)
    require(
        not data["complete"] and len(data["attempts"]) == 35,
        "expected original failed path",
    )
    return data


def check_inputs(folder, label, reference):
    binding, status = progress.diag.job_header(folder)
    require(
        label in (*LABELS, *RETAIN_LABELS, *RESTART_LABELS, *RECHECK_LABELS)
        and not binding["parent_job_id"]
        and binding["checkpoint_interval"] == 8,
        "not an original 8-step job",
    )
    for field in ("mesh_sha256", "ground_sha256"):
        require(
            binding["identity"][field] == reference["provenance"][field],
            "mismatched model identity",
        )
    for name in ("mesh.json", "ground.json"):
        key = "inputs/" + name
        require(
            binding["files_sha256"][key]
            == reference["files_sha256"][name]
            == replay.sha(folder / key),
            "wrong model",
        )
    case = load(folder / "inputs/case.json")
    require(
        replay.sha(folder / "inputs/case.json")
        == binding["files_sha256"]["inputs/case.json"],
        "changed case",
    )
    if label == "h9":
        require(
            replay.sha(folder / "inputs/case.json")
            == "14962b7a9c88daa7eae1feaad044519fc51c49b14676b84c94407cdc50994b6f",
            "different reference h9 case",
        )
    settings = case["settings"]
    expected = copy.deepcopy(reference["settings"])
    if label == "aitken":
        expected["geostatic_aitken"] = True
    else:
        expected["tangent_perturbation"] = 1e-9
    if label in (*RETAIN_LABELS, *RESTART_LABELS, *RECHECK_LABELS):
        restart = {"retain300": 300, "recheck500": 500}.get(label, 180)
        mode = "retain" if label in RESTART_LABELS else "secant"
        if label == "recheck500":
            mode = "recheck"
            expected["geostatic_recheck_step"] = True
        receipt = load(PREVIOUS / f"{mode}-r{restart}-input.json")
        require(
            binding["files_sha256"]["inputs/case.json"]
            == receipt["files_sha256"]["case.json"],
            f"different restart {restart} case",
        )
        expected["linear_solver"]["options"]["restart"] = restart
        expected["geostatic_secant"] = True
    if label in (*RESTART_LABELS, *RECHECK_LABELS):
        expected["geostatic_retain_iterate"] = True
    require(canonical(settings) == canonical(expected), "wrong controls")
    require(
        binding["identity"]["solver_binary_sha256"]
        in [v for k, v in binding["files_sha256"].items() if k.startswith("solver/")],
        "unbound solver",
    )
    return status["job_id"], binding["identity"], case


def compress(row, *, method="csr_gmres_ilu0"):
    sweeps = row["sweeps"]
    require(
        row["stage"] == STAGE and row["stageIndex"] == 0 and len(sweeps) <= 1,
        "not a geostatic trial",
    )
    steps = sweeps[0]["steps"] if sweeps else []
    require(steps or row["tag"] != "ok", "missing accepted history")
    force = []
    partitions = []
    solves = []
    for index, step in enumerate(steps):
        require(
            len(step["solves"]) <= 1
            and (step["solves"] or index == len(steps) - 1)
            and 0 <= step["force"] < float("inf")
            and step["partitions"] >= 1,
            "unexpected material or linear history",
        )
        force.append(step["force"])
        partitions.append(step["partitions"])
        if step["solves"]:
            info = step["solves"][0]
            require(
                info["method"] == method
                and 0 < info["iterations"] <= 3000
                and 0 <= info["residual"] <= 1e-10,
                "unexpected linear solve",
            )
            solves.append(info["iterations"])
    require(sum(solves) == row["linearIterations"], "wrong iteration count")
    if row["tag"] == "ok":
        require(
            len(solves) == len(steps) - 1 == row["iteration"] <= 35
            and force[-1] == row["force"] <= 1e-8,
            "inconsistent acceptance",
        )
    exhausted = 0
    if row["tag"] == "gmres":
        match = re.fullmatch(
            r"GMRES iteration limit 3000; true residual=([0-9.eE+-]+)", row["reason"]
        )
        require(
            match
            and 1e-10 < float(match[1]) < float("inf")
            and steps
            and not steps[-1]["solves"],
            "unrecognized GMRES stop",
        )
        exhausted = 3000
    markers = [
        [j, step["partitionRestart"]]
        for j, step in enumerate(steps)
        if "partitionRestart" in step
    ]
    return {
        **({"changes": markers} if markers else {}),
        "from": row["start"],
        "to": row["target"],
        "tag": row["tag"],
        "reason": row["reason"],
        "force": force,
        "parts": partitions,
        "linear": solves,
        "limit": exhausted,
        "returns": [
            i
            for i in range(1, len(force))
            if force[i] == force[0] and force[i - 1] != force[0]
        ],
    }


def totals(rows, *, detail=False, markers=False, recheck=False):
    # Compare prefixes ending *at the acceptance*, not later failed advances
    # or open work from the same starting load.
    points = {}
    success = discarded = accepted = rejected = 0
    corrections = wasted = predicted = 0
    retained = resets = steps = 0
    start = 0.0
    for i, row in enumerate(rows):
        require(
            row["from"] == start and start < row["to"] <= 1,
            "different parent coordinate",
        )
        if markers:
            for _, change in row.get("changes", []):
                require(
                    change in ("retain", "reset") or (recheck and change == "step"),
                    "unknown repartition action",
                )
                retained += int(change == "retain")
                resets += int(change == "reset")
                steps += int(change == "step")
        if row["tag"] == "open":
            require(i == len(rows) - 1, "interrupted attempt")
        elif row["tag"] == "ok":
            start = row["to"]
            success += sum(row["linear"])
            accepted += 1
            corrections += len(row["linear"])
            predicted += int(not row["linear"])
            points[start] = {
                "accepted": accepted,
                "rejected": rejected,
                "accepted_work": success,
                "rejected_work": discarded,
                "total": success + discarded,
            }
            if detail:
                points[start].update(
                    accepted_solves=corrections,
                    rejected_solves=wasted,
                    zero_updates=predicted,
                )
            if markers:
                points[start].update(retained=retained, resets=resets)
                if recheck:
                    points[start]["steps"] = steps
        else:
            discarded += sum(row["linear"]) + row["limit"]
            wasted += len(row["linear"]) + int(row["limit"] > 0)
            rejected += 1
    return points


def shared_points(paths, *, detail=False):
    left, right = [
        totals(
            p["rows"],
            detail=detail,
            markers=p.get("label") in (*RESTART_LABELS, *RECHECK_LABELS),
            recheck=p.get("label") == "recheck500",
        )
        for p in paths
    ]
    shared = sorted(left.keys() & right.keys())
    return [{"load": key, "left": left[key], "right": right[key]} for key in shared]


def compare(paths, reference):
    rows = paths[0]["rows"]
    matched = 0
    identical = 0
    for new, old in zip(rows, reference["attempts"]):
        if new["tag"] == "open" or (new["from"], new["to"], new["tag"] == "ok") != (
            old["progress_from"],
            old["progress_to"],
            old["accepted"],
        ):
            break
        matched += 1
        if identical + 1 == matched and (
            new["reason"],
            len(new["linear"]) if old["accepted"] else None,
            new["force"][-1] if old["accepted"] else None,
        ) == (old["reason"], old["newton_iterations"], old["relative_force_residual"]):
            identical += 1
    return {
        "shared": shared_points(paths),
        "original_schedule_prefix": matched,
        "original_decision_prefix": identical,
        "original_end": reference["progress"],
        "original_count": len(reference["attempts"]),
    }


def collect(
    folders, verify=False, *, secant=False, retain=False, restart=False, recheck=False
):
    require(sum((secant, retain, restart, recheck)) <= 1, "choose only one comparison")
    ref = baseline()
    source = None
    paths = []
    labels = RETAIN_LABELS if retain else SECANT_LABELS if secant else LABELS
    if restart:
        labels = RESTART_LABELS
    if recheck:
        labels = RECHECK_LABELS
    for label, folder in zip(labels, folders, strict=True):
        job, identity, case = check_inputs(folder, label, ref)
        case["settings"] = ref["settings"]
        if source is None:
            source = canonical(case)
        require(canonical(case) == source, "different construction or boundary data")
        snap = progress.snapshot(folder, verify=verify)
        require(job == snap["job"] and snap["limits"]["geostatic"] == 1e-8, "wrong job")
        rows = [compress(row) for row in snap["trials"] if row["stageIndex"] == 0]
        accepted = [r["to"] for r in rows if r["tag"] == "ok"]
        last = accepted[-1] if accepted else 0.0
        paths.append(
            {
                "label": label,
                "job": job,
                "identity": identity,
                "observed": snap["observed"],
                "state": snap["state"],
                "trace": snap["trace"],
                "saved": snap["recovery"],
                "last": last,
                "rows": rows,
            }
        )
    if recheck:
        return {
            "schema": "griffiths-recheck-paths/1",
            "paths": paths,
            "shared": shared_points(paths, detail=True),
        }
    if restart:
        require(
            paths[0]["identity"]["solver_binary_sha256"]
            == paths[1]["identity"]["solver_binary_sha256"],
            "different solver builds",
        )
        return {
            "schema": "griffiths-restart-paths/1",
            "paths": paths,
            "shared": shared_points(paths, detail=True),
        }
    if secant or retain:
        return {
            "schema": "griffiths-retain-paths/1"
            if retain
            else "griffiths-secant-paths/1",
            "paths": paths,
            "shared": shared_points(paths, detail=True),
        }
    return {"schema": "griffiths-paired-paths/1", "paths": paths, **compare(paths, ref)}


def restart_template(template):
    # Existing archived reports must remain reproducible byte for byte.
    edits = (
        (
            'D.schema==="griffiths-retain-paths/1"',
            'D.schema==="griffiths-restart-paths/1"',
        ),
        (
            '["変位保持あり","変位保持なし"]',
            '["変位保持 ・ 再始動 300","変位保持 ・ 再始動 180"]',
        ),
        ('["保持あり","保持なし"]', '["再始動 300","再始動 180"]'),
        ("茶色の線は保持なしの最終受理点", "茶色の線は再始動 180 の最終受理点"),
        (
            "両方とも変位予測あり、差分幅 10⁻⁹、再始動 180。実行ファイルが異なる場合は予測時の材料分割なども結果に影響します。",
            "両方とも変位予測と変位保持を使用。再始動間隔だけを変えました。同じ荷重に達した時点で比較してください。反復数の比から所要時間の比は求められません。",
        ),
        ('["retain_180","secant_180"]', '["retain_300","retain_180"]'),
        ("fields=i=>retain&&!i?", "fields=i=>retain?"),
        ("(!i||r.changes?", "(retain||r.changes?"),
        ('"retain-gmres.csv"', '"restart-gmres.csv"'),
    )
    for old, new in edits:
        require(template.count(old) == 1, "invalid restart template")
        template = template.replace(old, new)
    return template


def recheck_template(template):
    # Specialize the original layout without changing earlier evidence pages.
    text = restart_template(template)
    edits = (
        ("griffiths-restart-paths/1", "griffiths-recheck-paths/1"),
        (
            '["変位保持 ・ 再始動 300","変位保持 ・ 再始動 180"]',
            '["補正を再評価 ・ 再始動 500","変位保持 ・ 再始動 300"]',
        ),
        ('["再始動 300","再始動 180"]', '["再評価 500","保持 300"]'),
        (
            "茶色の線は再始動 180 の最終受理点",
            "茶色の線は変位保持・再始動 300 の最終受理点",
        ),
        (
            "両方とも変位予測と変位保持を使用。再始動間隔だけを変えました。同じ荷重に達した時点で比較してください。反復数の比から所要時間の比は求められません。",
            "再評価の有無、再始動間隔、実行ファイルが異なります。補正の使用回数には棄却した試行も含みます。反復数だけでは所要時間を比較できません。",
        ),
        ('["retain_300","retain_180"]', '["recheck_500","retain_300"]'),
        ('"restart-gmres.csv"', '"recheck-gmres.csv"'),
        (
            '[...cols,"retained","resets"]',
            '[...cols,"retained","resets",...(!i?["steps"]:[])]',
        ),
        ('reset:"■"', 'reset:"■",step:"●"'),
        (
            "▲ 現在値を保持　■ 初期変位に復帰",
            "● 再評価した補正を使用　▲ 現在値を保持　■ 初期変位に復帰",
        ),
        (
            'd:action==="retain"?',
            'd:action==="step"?"M-5 0a5 5 0 1 0 10 0a5 5 0 1 0 -10 0":action==="retain"?',
        ),
        (
            'action==="reset"?"　復帰":""',
            'action==="reset"?"　復帰":action==="step"?"　補正を使用":""',
        ),
        (
            "+fmt(v.resets)+' 回</dd>'",
            '+fmt(v.resets)+\' 回</dd>\'+(v.steps==null?"":"<dt>再評価した補正を使用</dt><dd>"+fmt(v.steps)+" 回</dd>")',
        ),
        (
            "(retain?'<dt>分割変更時の保持 / 復帰</dt><dd>'",
            "(retain?'<dt>分割変更時の保持 / 復帰'+(!i?\" / 補正\":\"\")+'</dt><dd>'",
        ),
        ('["retain","reset"].map', '["retain","reset",...(!i?["step"]:[])].map'),
    )
    for old, new in edits:
        require(text.count(old) == 1, "invalid recheck template: " + old)
        text = text.replace(old, new)
    return text


def html(data, watch=None):
    template = TEMPLATE.read_text(encoding="utf8")
    if data.get("schema") == "griffiths-restart-paths/1":
        template = restart_template(template)
    elif data.get("schema") == "griffiths-recheck-paths/1":
        template = recheck_template(template)
    refresh = ""
    if watch and not all(p["state"] in progress.TERMINAL for p in data["paths"]):
        require(type(watch) is int and 5 <= watch <= 3600, "invalid refresh interval")
        refresh = f'<meta http-equiv="refresh" content="{watch}">'
    require(
        template.count("__DATA__") == template.count("__REFRESH__") == 1, "template"
    )
    return (
        template.replace("__REFRESH__", refresh)
        .replace("__DATA__", canonical(data).decode().replace("<", "\\u003c"))
        .encode()
    )


def archive(
    folders, output, *, secant=False, retain=False, restart=False, recheck=False
):
    """Freeze the published prefixes, even if either job has since advanced."""
    require(
        not output.exists()
        and not output.is_symlink()
        and not any(output.resolve().is_relative_to(f.resolve()) for f in folders),
        "new archive outside the jobs required",
    )
    data = collect(
        folders, True, secant=secant, retain=retain, restart=restart, recheck=recheck
    )
    files = {"index.html": html(data)}
    for folder, path in zip(folders, data["paths"], strict=True):
        trace = path["trace"]
        require(path["saved"] and path["saved"]["verified"], "await the first recovery")
        label = path["label"]
        with (folder / "progress.jsonl").open("rb") as stream:
            raw = b"".join(islice(stream, trace["events"]))
        require(
            hashlib.sha256(raw).hexdigest() == trace["sha256"],
            "progress changed before archiving",
        )
        manifest = (folder / "job.json").read_bytes()
        require(
            progress.diag.job_json(manifest)["job_id"] == path["job"], "changed job"
        )
        files[label + "-job.json"] = manifest
        files[label + ".jsonl.gz"] = gzip.compress(raw, mtime=0)
    output.mkdir()
    for name, content in files.items():
        with (output / name).open("xb") as stream:
            stream.write(content)
    print([p["last"] for p in data["paths"]], "shared", len(data["shared"]))


def monitor(
    folders,
    path,
    watch=None,
    verify=False,
    *,
    secant=False,
    retain=False,
    restart=False,
    recheck=False,
):
    require(
        path.suffix in (".json", ".html")
        and not path.exists()
        and not path.is_symlink()
        and not any(path.resolve().is_relative_to(f.resolve()) for f in folders),
        "use a new file outside the jobs",
    )
    require(watch is None or 5 <= watch <= 3600, "interval must be 5..3600 s")
    prior = None
    history = None
    while True:
        data = collect(
            folders,
            verify,
            secant=secant,
            retain=retain,
            restart=restart,
            recheck=recheck,
        )
        pair = data["paths"]
        if history:
            for a, b in zip(history, pair, strict=True):
                require(
                    a["job"] == b["job"]
                    and a["trace"]["events"] <= b["trace"]["events"],
                    "job changed",
                )
        content = (
            html(data, watch) if path.suffix == ".html" else canonical(data) + b"\n"
        )
        prior = progress.publish(path, content, prior)
        history = pair
        print([p["last"] for p in pair], "shared", len(data["shared"]), flush=True)
        if not watch or all(p["state"] in progress.TERMINAL for p in pair):
            return
        time.sleep(watch)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("alternative", type=Path, help="Aitken, secant or retention job")
    p.add_argument("baseline", type=Path, help="h9, or restart 180 with --retain")
    p.add_argument("output", type=Path)
    p.add_argument("--verify-recovery", action="store_true")
    method = p.add_mutually_exclusive_group()
    method.add_argument(
        "--recheck",
        action="store_true",
        help="compare restart 500 with recheck against restart 300 with retention",
    )
    method.add_argument(
        "--restart",
        action="store_true",
        help="compare retention jobs at restart 300 and 180, in that order",
    )
    method.add_argument(
        "--secant",
        action="store_true",
        help="compare the secant predictor and restart 180 to restart 60",
    )
    method.add_argument(
        "--retain",
        action="store_true",
        help="compare two restart 180 jobs, with retention first",
    )
    output = p.add_mutually_exclusive_group()
    output.add_argument("--watch", type=int)
    output.add_argument(
        "--archive",
        action="store_true",
        help="write HTML, manifests and compressed traces to a new folder after verifying recovery",
    )
    a = p.parse_args()
    jobs = (a.alternative, a.baseline)
    if a.archive:
        archive(
            jobs,
            a.output,
            secant=a.secant,
            retain=a.retain,
            restart=a.restart,
            recheck=a.recheck,
        )
    else:
        monitor(
            jobs,
            a.output,
            a.watch,
            a.verify_recovery,
            secant=a.secant,
            retain=a.retain,
            restart=a.restart,
            recheck=a.recheck,
        )
