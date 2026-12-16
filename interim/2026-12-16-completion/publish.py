"""Build a local read-only viewer and a separate reproducible data archive."""

import csv
import hashlib
import json
import math
import shutil
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def contact(root, side):
    stem = root / f"surface-{side}"
    meta = json.loads(stem.with_suffix(".json").read_text(encoding="utf8"))
    with stem.with_suffix(".csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    check(
        meta["direction"] == side
        and meta["checked"] == meta["normal"]["below"] == len(rows) == 3299
        and not meta["exhausted"],
        "incomplete contact run",
    )
    values = []
    for j, r in enumerate(rows, 858):
        a, b, c, d = map(
            float,
            [
                r["relative"],
                r["upper_normal_plus_rule_difference"],
                r["rule_difference"],
                r["with_normal"],
            ],
        )
        n, h = int(r["leaves"]), int(r["depth"])
        opened = 1050 <= j <= 2002 or 3614 <= j <= 3705
        check(
            int(r["step"]) == j
            and int(r["open"]) == opened
            and ((n == h == 0) if opened else (n > 0 and h > 0)),
            "wrong coverage",
        )
        check(
            0 <= a <= d <= b < 1e-10
            and c >= 0
            and math.isclose(c + d, b, abs_tol=1.0e-25)
            and float(r["yield"]) <= 1e-8,
            "failed check",
        )
        values.append([a, b, c, n, h])
    check(
        max(v[0] for v in values) == meta["extrema"]["relative"]["max"], "wrong maximum"
    )
    return values


def bundle(root, base, viewer):
    book = json.loads((root / "slope.json").read_text(encoding="utf8"))
    outputs = [root / "slope.json"]
    raw = []
    summary = {}
    for case in ("staggered", "delaunay"):
        row = book["cases"][case]
        p = root / (case + ".npz")
        check(
            (base is None or row["sha256"] == sha(p))
            and row["elements"] == 6400
            and row["force_kn"] == 4400
            and row["rust"]["progress"] == 1
            and row["rust"]["relative_free_residual"] < 1e-9,
            "slope data",
        )
        raw.append(p)
        summary[case] = {k: row[k] for k in ("history", "rust", "relative_l2")}
    data = {"contact": {}, "slope": summary}
    for s in ("plus", "minus"):
        data["contact"][s] = contact(root, s)
        outputs.extend(root / f"surface-{s}.{suffix}" for suffix in ("csv", "json"))
        if base is not None:
            raw.extend(
                [
                    root / f"surface-{s}.npz",
                    root / f"{s}857.npz",
                    base / f"eight{s}.npz",
                ]
            )
    viewer.mkdir(parents=True)
    html = (HERE / "review.html").read_text(encoding="utf8")
    check(html.count("__DATA__") == 1, "missing placeholder")
    (viewer / "index.html").write_text(
        html.replace(
            "__DATA__", json.dumps(data, allow_nan=False, separators=(",", ":"))
        ),
        encoding="utf8",
        newline="\n",
    )
    for p in outputs:
        shutil.copyfile(p, viewer / p.name)
    archives = [(viewer.with_suffix(".zip"), sorted(viewer.iterdir()))]
    if base is not None:
        archives.append((viewer.with_name(viewer.name + "-Data.zip"), outputs + raw))
    for dest, paths in archives:
        hashes = {p.name: sha(p) for p in paths}
        with zipfile.ZipFile(
            dest, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=3
        ) as archive:
            for p in paths:
                archive.write(p, p.name)
            archive.writestr("SHA256.json", json.dumps(hashes, indent=2) + "\n")
        with zipfile.ZipFile(dest) as archive:
            for k, v in hashes.items():
                check(
                    hashlib.sha256(archive.read(k)).hexdigest() == v, "corrupt archive"
                )
        print(dest, dest.stat().st_size, sha(dest), flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--view":
        bundle(HERE, None, Path(sys.argv[2]))
    elif len(sys.argv) == 4:
        bundle(*map(Path, sys.argv[1:]))
    else:
        raise SystemExit("publish.py --view OUT | RESULTS INPUTS OUT")
