"""Build the offline comparison view from committed evidence using only Python."""

import argparse
import csv
import hashlib
import json
import shutil
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
TRAVEL = HERE.parent / "2026-12-12-contact-trace" / "contact-travel"
DATA = ("bench.json", "observations.csv", "history.csv", "slip.json")


def digest(p):
    with p.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def archive(folder):
    files = sorted(q for q in folder.iterdir() if q.is_file())
    checks = {q.name: digest(q) for q in files}
    index = folder / "SHA256.json"
    index.write_text(json.dumps(checks, indent=2) + "\n", encoding="utf8")
    with zipfile.ZipFile(
        folder.with_name(folder.name + ".zip"),
        "x",
        compression=zipfile.ZIP_DEFLATED,
        compresslevel=5,
    ) as z:
        for q in files + [index]:
            z.write(q, q.name)


def comparison():
    data = json.loads((HERE / "bench.json").read_bytes())
    cases = data["cases"]
    records = []
    with (HERE / "observations.csv").open(encoding="utf8") as src:
        rows = csv.reader(src)
        labels = next(rows)
        for row in rows:
            records.append(list(map(float, row)))
    if len(records) != 661:
        raise ValueError("incomplete point set")
    data["nodes"] = [r[:4] for r in records]
    for name, case in cases.items():
        case["curve"] = []
        if case["rust"]["progress"] == 1:
            k = labels.index(name + "_x_m")
            case["field"] = [r[k : k + 2] for r in records]
    with (HERE / "history.csv").open(encoding="utf8") as src:
        for row in csv.DictReader(src):
            cases[row["case"]]["curve"].append(
                [float(row["gravity_fraction"]), float(row["peak_at_661_mm"])]
            )
    for case in cases.values():
        q = case["rust"]
        if (
            len(case["curve"]) != q["increments"]
            or case["curve"][-1][0] != q["progress"]
        ):
            raise ValueError("incomplete history")
    contact = []
    last = json.loads((HERE / "slip.json").read_bytes())["last"]
    for step in range(858, last + 1):
        path = TRAVEL / f"fixed-{step}.json"
        proof = json.loads(path.read_bytes())
        if proof["step"] != step:
            raise ValueError("incorrect contact record")
        if contact and proof["prior"] != contact[-1]["sha256"]:
            raise ValueError("broken endpoint link")
        for side in ("plus", "minus"):
            row = proof["sides"][side]
            after = row["after"]
            if after["status"] != "below" or after["upper"] >= 10**8:
                raise ValueError("unresolved contact")
            contact.append(
                {
                    "step": proof["step"],
                    "side": side,
                    "upper": after["upper"] / proof["units"],
                    "error_pm": row["corrected_error_upper"] / 1e6,
                    "history": after["history_upper"] / proof["units"],
                    "sha256": digest(path),
                }
            )
    data["contact"] = contact
    return data


def publish(view, raw, fields=None):
    data = comparison()
    view.mkdir(parents=True, exist_ok=False)
    for name in DATA:
        shutil.copyfile(HERE / name, view / name)
    for pattern in (
        *sorted({f"fixed-{item['step']}.json" for item in data["contact"]}),
        "transport-859.json",
        "feedback-859.json",
        "transport-860.json",
        "feedback-860.json",
    ):
        for path in TRAVEL.glob(pattern):
            shutil.copyfile(path, view / path.name)
    template = (HERE / "view.html").read_text(encoding="utf8")
    payload = json.dumps(data, allow_nan=False, separators=(",", ":")).replace(
        "<", r"\u003c"
    )
    (view / "index.html").write_text(
        template.replace("__DATA__", payload), encoding="utf8"
    )
    archive(view)
    if raw is not None:
        folder = view.with_name(view.name + "-Data")
        folder.mkdir()
        for name, item in data["cases"].items():
            src = raw / (name + ".npz")
            if digest(src) != item["sha256"]:
                raise ValueError("changed archive: " + name)
            shutil.copyfile(src, folder / src.name)
        for path in raw.glob("ep*.json"):
            if path.name in (
                "epplus.json",
                "epminus.json",
                "ep859plus.json",
                "ep859minus.json",
            ):
                shutil.copyfile(path, folder / path.name)
        for side in ("plus", "minus"):
            shutil.copyfile(raw / f"fb859{side}.json", folder / f"fb859{side}.json")
            shutil.copyfile(raw / f"fb860{side}.json", folder / f"fb860{side}.json")
            if fields is not None:
                name = f"surface-{side}.npz"
                shutil.copyfile(fields / name, folder / name)
        certified = raw / "last" if data["contact"][-1]["step"] == 859 else raw
        for path in certified.glob("cert*.json"):
            shutil.copyfile(path, folder / path.name)
        shutil.copyfile(HERE / "bench.json", folder / "bench.json")
        archive(folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("view", type=Path)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--fields", type=Path)
    args = parser.parse_args()
    publish(args.view, args.raw, args.fields)
