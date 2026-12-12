"""Generate an offline field-by-field review from audited, exact accepted grids."""

import argparse
import json
import math
from pathlib import Path

import numpy as np

from assess import CATEGORIES, GRID, STAGES, History, metric
from uniform import HERE, P3, P4, LEVELS, ROUTES, read, require, sha, level_dir

SIZE = 16
LABELS = {
    "plastic_slip": ("塑性滑り", "m", "接触点"),
    "accumulated": ("累積滑り", "m", "接触点"),
    "jump": ("変位ジャンプ", "m", "接触点"),
    "gap": ("法線ギャップ", "m", "接触点"),
    "traction": ("接触力密度", "kPa", "接触点"),
    "contact_status": ("接触状態", "分類", "接触点"),
    "elastic_energy": ("弾性エネルギー", "kPa·m", "接触点"),
    "plastic_dissipation": ("摩擦散逸", "kPa·m", "接触点"),
    "numerical_dissipation": ("数値散逸", "kPa·m", "接触点"),
    "endpoint_work": ("端点仕事", "kPa·m", "接触点"),
    "u": ("変位", "m", "節点"),
    "reaction": ("反力", "kN", "節点"),
    "stress": ("有効応力", "kPa", "土の積分点"),
    "strain": ("ひずみ", "無次元", "土の積分点"),
    "void": ("間隙比", "無次元", "土の積分点"),
    "pore": ("間隙水圧", "kPa", "土の積分点"),
    "plastic_strain": ("塑性ひずみ", "無次元", "土の積分点"),
    "equivalent_plastic_strain": ("相当塑性ひずみ", "無次元", "土の積分点"),
    "plastic_work": ("塑性仕事", "kPa", "土の積分点"),
    "material_return": ("材料の戻り先", "分類", "土の積分点"),
    "physical_pressure": ("接触面水圧", "kPa", "接触点"),
    "water_load": ("水圧荷重", "kN", "節点"),
}
STAGE_NAMES = ("初期釣合い", "せん断", "開離", "再接触", "反転", "再載荷", "復帰")


def previous(route):
    if route == "original":
        source = P4 / "c01/summary.json"
        ref = read(source)["original_fixed_fields"]
    else:
        source = P3 / "c01/fixed/summary.json"
        ref = {k: v["common"] for k, v in read(source)["fields"].items()}
    require(ref.keys() == LABELS.keys(), "baseline field list")
    table = {}
    for k, row in ref.items():
        if k in CATEGORIES:
            counts = (
                row["mismatch"]
                if route == "original"
                else [row["coarse_mismatches"], row["fine_mismatches"]]
            )
            table[k] = dict(mismatches=counts, meets=counts == [0, 0])
        else:
            table[k] = dict(
                **row, meets=row["trend"] in ("identical", "decreasing_aligned")
            )
    require(
        sum(v["meets"] for v in table.values())
        == {"original": 11, "alternate": 17}[route],
        "changed baseline",
    )
    return sha(source), table


def consistent(actual, expected):
    for key, value in actual.items():
        if type(value) is float:
            require(
                math.isclose(value, expected[key], rel_tol=1e-12, abs_tol=1e-15),
                key + " drift",
            )
        else:
            require(value == expected[key], key + " mismatch")


def detail(k, arr, expected):
    """For one stage, separate the signed dot product from the two norms."""
    a, b, c = arr
    require(a.shape[0] == GRID and expected["points"] == GRID, "incomplete grid")
    current = metric(k, a, b, c)
    consistent(current, expected)
    if k in CATEGORIES:
        return current
    ab, bc = a - b, b - c
    x, y = ab.reshape(GRID, -1), bc.reshape(GRID, -1)
    dot = (x * y).sum(axis=1)

    def blocks(v):
        return (v * v).reshape(GRID // SIZE, -1).sum(axis=1)

    e1, e2 = blocks(x), blocks(y)
    contributions = dot.reshape(GRID // SIZE, SIZE).sum(axis=1)
    norm = current["coarse_norm"] * current["fine_norm"]
    if norm:
        require(abs(float(dot.sum()) / norm - current["cosine"]) < 1e-12, "direction")
    distance = np.abs(a - c)
    where = tuple(int(v) for v in np.unravel_index(distance.argmax(), distance.shape))
    peak = None
    if distance[where]:
        peak = dict(
            sample=where[0] + 1,
            point=where[1],
            component=where[2] if len(where) > 2 else None,
            values=[float(v[where]) for v in arr],
            difference=float(distance[where]),
        )
    return dict(
        **current,
        positive=float(dot[dot > 0].sum()),
        negative=float(dot[dot < 0].sum()),
        peak=peak,
        blocks=[
            [float(f"{x:.6g}") for x in row]
            for row in zip(np.sqrt(e1), np.sqrt(e2), contributions, strict=True)
        ]
        if np.any(e1 + e2)
        else [],
    )


def summarize(k, arr, report):
    require(all(len(a) == len(STAGES) * GRID for a in arr), "incomplete history")
    common = metric(k, *arr)
    consistent(common, report["common"])
    stages = []
    for i, s in enumerate(STAGES):
        segment = [a[i * GRID : (i + 1) * GRID] for a in arr]
        stages.append(detail(k, segment, report["by_stage"][s]))
    if k not in CATEGORIES:
        norm = common["coarse_norm"] * common["fine_norm"]
        for key in ("coarse_norm", "fine_norm"):
            require(
                math.isclose(
                    math.hypot(*(s[key] for s in stages)), common[key], rel_tol=1e-12
                ),
                "stage norms",
            )
        for s in stages:
            s["contribution"] = (s["positive"] + s["negative"]) / norm if norm else None
        if norm:
            require(
                abs(math.fsum(s["contribution"] for s in stages) - common["cosine"])
                < 1e-12,
                "stage contributions",
            )
    return dict(common=common, stages=stages)


def profile(work, report, route, *, refined=False):
    fixed = route == "corrected"
    source = "alternate" if fixed else route
    row = report if fixed else report["routes"][source]
    prior, old = previous(source)
    require(
        row["common_coordinates"] == len(STAGES) * GRID
        and row["fields"].keys() == LABELS.keys(),
        "incomplete report",
    )
    histories = []
    jobs = []
    for n in LEVELS:
        entry = row["levels"][str(n)]
        if fixed:
            entry = entry["candidate"]
        folder = level_dir(work, source, n, refined)
        h = History(folder / "fields", "native", GRID, entry["stages"])
        require(
            entry["complete"]
            and h.meta == entry["fields"]
            and entry["reassembly"]["measured"] == h.count
            and sha(folder / "input.json") == entry["input_sha256"],
            "wrong input or history",
        )
        histories.append(h)
        jobs.append(
            dict(
                n=n,
                accepted=entry["accepted"],
                attempts=entry["attempts"],
                by_stage=[s["attempts"] for s in entry["stages"]],
                residual=entry["reassembly"]["maxima"]["force_residual_ratio"],
            )
        )
    fields = {
        k: dict(
            previous=old[k],
            **summarize(k, [h.grid(k, GRID) for h in histories], row["fields"][k]),
        )
        for k in LABELS
    }
    count = sum(f["common"]["meets"] for f in fields.values())
    require(
        count == row["meets_on_prefix"]
        and row["finite_three_level_gate"] == (count == len(fields)),
        "gate",
    )
    return dict(
        fields=fields,
        jobs=jobs,
        previous_sha256=prior,
        passed=count,
        previous_count=sum(v["meets"] for v in old.values()),
    )


def build(work, corrected, *, refined=False, closure=None, closing_root=None):
    routes = {}
    main = work / "report.json"
    report = read(main)
    for route in ROUTES:
        routes[route] = profile(work, report, route)
    ids = [sha(main)]
    if corrected:
        extra = corrected / "report.json"
        paired = read(extra)
        require(paired["previous_report_sha256"] == ids[0], "unrelated corrected study")
        routes["corrected"] = profile(corrected, paired, "corrected")
        ids.append(sha(extra))
    if refined:
        local = work / "refined.json"
        linked = read(local)
        require(linked["fixed_sha256"] == ids[0], "unrelated refinement study")
        for route in ROUTES:
            routes["local_" + route] = profile(work, linked, route, refined=True)
        ids.append(sha(local))
    if closure:
        basic = closure / "report.json"
        constrained = read(basic)
        require(
            constrained["build"]["baseline_sha256"] == ids[0], "unrelated closure study"
        )
        for route in ROUTES:
            routes["closed_" + route] = profile(closure, constrained, route)
        ids.append(sha(basic))
        if refined:
            both = closure / "refined.json"
            joined = read(both)
            require(
                joined["fixed_sha256"] == sha(basic)
                and joined["without_closure_sha256"] == sha(local),
                "unrelated combined study",
            )
            for route in ROUTES:
                routes["both_" + route] = profile(closure, joined, route, refined=True)
            ids.append(sha(both))
    if closing_root:
        require(refined, "closing root requires the paired local refinement")
        proposal = closing_root / "refined.json"
        rooted = read(proposal)
        require(
            rooted["build"]["refined_sha256"] == sha(local)
            and rooted["build"]["proposal"] == "same_side_closing"
            and rooted["local_floor_by_level"] == linked["local_floor_by_level"],
            "unrelated closure proposal",
        )
        for route in ROUTES:
            for n in LEVELS:
                case = rooted["routes"][route]["levels"][str(n)]
                base = linked["routes"][route]["levels"][str(n)]
                require(
                    case["input_sha256"] == base["input_sha256"]
                    and "closing_audit" in case,
                    "unmatched closing proposal input",
                )
            routes["root_" + route] = profile(closing_root, rooted, route, refined=True)
        ids.append(sha(proposal))
    return dict(
        labels=LABELS,
        stages=STAGE_NAMES,
        grid=GRID,
        block_size=SIZE,
        routes=routes,
        report_sha256=ids,
    )


def render(model):
    skeleton = (HERE / "review.template.html").read_text(encoding="utf-8")
    require(skeleton.count("__STUDY__") == 1, "invalid template")
    payload = json.dumps(
        model, separators=(",", ":"), ensure_ascii=False, allow_nan=False
    )
    return skeleton.replace("__STUDY__", payload.replace("<", "\\u003c"))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--corrected", type=Path)
    cli.add_argument("--refine-local", action="store_true")
    cli.add_argument("--closure", type=Path)
    cli.add_argument("--closing-root", type=Path)
    args = cli.parse_args()
    model = build(
        args.work,
        args.corrected,
        refined=args.refine_local,
        closure=args.closure,
        closing_root=args.closing_root,
    )
    with args.output.open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(render(model))
    for key, r in model["routes"].items():
        print(key, r["previous_count"], r["passed"])
