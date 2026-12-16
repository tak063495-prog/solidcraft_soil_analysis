"""Build the offline verification summary and a checked archive of the numerical data."""

import argparse
import hashlib
import itertools
import json
import zipfile
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import kernel
from patch_dump import PINS, archive_depth

HERE = Path(__file__).resolve().parent
CONTACT = HERE.parent / "2026-12-12-contact-trace/contact-travel"


def read(file):
    return json.loads(file.read_bytes())


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


@dataclass(frozen=True)
class Edition:
    folder: Path
    previous: Path
    first: int
    check_plan: Callable
    extras: tuple = ()


EXTENSION = Edition(
    HERE,
    HERE.parent / "2026-12-16-continued",
    862,
    lambda previous, slope, plan: slope["rust"]["progress"] == plan[-1]["tail"][-1],
    ("preflight-plus", "preflight-minus", "preflight-865-plus", "preflight-865-minus"),
)


def summary(edition=EXTENSION):
    slope = read(edition.folder / "slope.json")
    diag = read(edition.folder / "switch.json")
    tangent = read(edition.folder / "tangent.json")
    fold = read(edition.folder / "fold.json")
    previous = read(edition.previous / "slope.json")
    slip = read(edition.folder / "slip.json")
    discrepancies = []
    for side, paths in slip["sides"].items():
        for key, part in paths.items():
            for row in part["endpoints"]:
                for metric in ("field", "signed"):
                    v = row[metric]
                    if (
                        v["status"] == "exceeds"
                        and 10**6 < v["lower_ppb"] <= v["upper_ppb"]
                    ):
                        discrepancies.append(
                            {
                                "side": side,
                                "path": key,
                                "metric": metric,
                                "step": row["step"],
                                **v,
                            }
                        )
                    elif (
                        v["status"] != "below"
                        or not 0 <= v["lower_ppb"] <= v["upper_ppb"] <= 10**6
                    ):
                        raise ValueError("unresolved slip difference")
    if not discrepancies or discrepancies != slip.get("failures"):
        raise ValueError("different slip failures")
    rust = slope["rust"]
    history = slope["history"]
    plan = read(edition.folder / "recipe.json")
    if not (
        slope["diagonal"] == "original"
        and slope["mesh"] == previous["mesh"]
        and slope["elements"] == 6400
        and not slope["midpoints"]
        and slope["points_per_element"] == 3
        and slope["mode"] == "fixed"
        and rust["increments"] == len(history)
        and all(0 < b[0] - a[0] <= 1 / 16 for a, b in itertools.pairwise(history))
        and all(row[1] == 1.35 and 0 <= row[3] < 1e-9 for row in history)
        and 0 < history[0][0] <= 1 / 16
        and edition.check_plan(previous, slope, plan)
        and previous["rust"]["progress"]
        < rust["progress"]
        == diag["start"]
        == tangent["load"]
        == history[-1][0]
        < 1
        and slope["sha256"] == diag["sha256"] == tangent["sha256"] == fold["sha256"]
        and not fold["full_candidate"]
        and fold["start"] == rust["progress"]
        and fold["auxiliary"][0]["load"] < fold["start"]
        and not any(row["solved"] for row in diag["trials"])
        and any(row["target"] == 1 for row in diag["trials"])
        and rust["relative_free_residual"] < 1e-9
        and "relative_l2" not in slope
    ):
        raise ValueError("incompatible slope evidence")
    entries = []
    head = sha(CONTACT / f"fixed-{edition.first - 1}.json")
    for step in range(edition.first, slip["last"] + 1):
        path = CONTACT / f"fixed-{step}.json"
        proof = read(path)
        if (
            proof["executor"] != kernel.EXECUTOR
            or proof["step"] != step
            or proof["prior"] != head
        ):
            raise ValueError("wrong predecessor")
        head = sha(path)
        for side in ("plus", "minus"):
            row = proof["sides"][side]
            a = row["after"]
            if not (
                a["status"] == "below"
                and 0 <= a["upper"] < 10**8
                and 0 <= row["factor_ppb"] < 10**9
                and row["corrected_error_upper"] + row["change_upper"] <= 10**9
            ):
                raise ValueError("unverified row")
            entries.append(
                (
                    step,
                    side,
                    a["history_upper"],
                    a["upper"],
                    row["factor_ppb"],
                    row["corrected_error_upper"],
                )
            )
    if head != slip["chain"]:
        raise ValueError("different slip archive")
    return entries, slope


def intervals_for(rows, slip):
    intervals = []
    for n, side, *_ in rows:
        paths = slip["sides"][side]
        values = {}
        for key in ("p8", "4", "5", "6"):
            (record,) = (r for r in paths[key]["endpoints"] if r["step"] == n)
            values[key] = [record["field"], record["signed"]]
        intervals.append([n, "正" if side == "plus" else "負", values])
    return json.dumps(intervals, ensure_ascii=False, allow_nan=False)


def publish(out, raw, reference, original, fields, *, edition=EXTENSION):
    rows, s = summary(edition)
    last = rows[-1][0]
    if (
        sha(original) != s["sha256"]
        or sha(reference) != read(edition.previous / "slope.json")["sha256"]
    ):
        raise ValueError("different slope data")
    out.mkdir()
    data = out / "verification.zip"
    with zipfile.ZipFile(
        data, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=4
    ) as z:
        for item in (
            "slope",
            "tangent",
            "switch",
            "recipe",
            "slip",
            "fold",
            *edition.extras,
        ):
            z.write(edition.folder / f"{item}.json", f"{item}.json")
        for key in ("transport", "feedback"):
            f = CONTACT / f"{key}-{last + 1}.json"
            z.write(f, "certificates/" + f.name)
        z.write(original, "original.npz")
        z.write(reference, "previous.npz")
        for side in ("plus", "minus"):
            name = f"surface-{side}.npz"
            z.write(fields / name, name)
        for n in range(edition.first, last + 1):
            for key in ("fixed", "feedback", "transport"):
                name = f"{key}-{n}.json"
                z.write(CONTACT / name, "certificates/" + name)
            for side in ("plus", "minus"):
                name = f"ep{n}{side}"
                endpoint = read(raw / (name + ".json"))
                if (
                    endpoint["sides"][side]
                    != read(CONTACT / f"fixed-{n}.json")["sides"][side]
                ):
                    raise ValueError("different endpoint evidence")
                z.write(raw / (name + ".json"), name + ".json")
                feedback = read(CONTACT / f"feedback-{n}.json")[side]
                z.writestr(f"fb{n}{side}.json", json.dumps(feedback))
                for level in (9, archive_depth(n)):
                    f = raw / f"{name}.depth-{level}.json"
                    if sha(f) != PINS[n, side, level]:
                        raise ValueError("different moments")
                    z.write(f, f.name)
        for side in ("plus", "minus"):
            f = raw / f"cert{last}" / f"cert{side}.json"
            z.write(f, f"cert{last}/{f.name}")
    parts = []
    for n, side, h, v, rate, error in rows:
        label = "正" if side == "plus" else "負"
        parts.append(
            f"<tr><td>{n}　{label}</td><td>{h / 1e8:.6%}</td><td>{v / 1e8:.6%}</td><td>{rate / 1e9:.9f}</td><td>{error / 1e6:.6f}</td></tr>"
        )
    warnings = []
    for issue in read(edition.folder / "slip.json").get("failures", []):
        side = {"minus": "負", "plus": "正"}[issue["side"]]
        metric = {"field": "滑り分布", "signed": "符号付き積分"}[issue["metric"]]
        low, high = (issue[k] / 1e7 for k in ("lower_ppb", "upper_ppb"))
        warnings.append(
            f"<p><strong>別の検査で基準超過</strong>　増分 {issue['step']} の {side}方向で、{issue['path']} の{metric}の差が {low:.7f}〜{high:.7f}% となり、基準の 0.1% を超えました。</p>"
        )
    r = s["rust"]
    page = (
        (HERE / "review.html")
        .read_text(encoding="utf8")
        .replace("@ROWS@", "".join(parts))
        .replace("@FAILURES@", "".join(warnings))
        .replace("@END@", str(last))
        .replace("@NEXT@", str(last + 1))
        .replace("@INTERVALS@", intervals_for(rows, read(edition.folder / "slip.json")))
        .replace("@HISTORY@", json.dumps(s["history"], allow_nan=False))
        .replace("@LOAD@", f"{100 * r['progress']:.7f}")
        .replace("@LEFT@", f"{100 * (1 - r['progress']):.7f}")
        .replace("@COUNT@", str(r["increments"]))
        .replace("@RES@", f"{r['relative_free_residual']:.5g}")
    )
    (out / "index.html").write_text(page, encoding="utf8")
    with zipfile.ZipFile(data) as z:
        if z.testzip() is not None:
            raise ValueError("bad archive")
    print(data, data.stat().st_size)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for key in ("out", "raw", "reference", "original", "fields"):
        p.add_argument(key, type=Path)
    opts = p.parse_args()
    publish(**vars(opts))
