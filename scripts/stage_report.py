"""Assemble a single, stand-alone HTML reader from one verified stage job."""

import argparse
import hashlib
import json
from pathlib import Path

if __package__:
    from . import stage_bodies as bodies
    from . import stage_review as review
    from . import stage_stress as stress
else:
    import stage_bodies as bodies
    import stage_review as review
    import stage_stress as stress

require = review.require
SCHEMA = "soil-fem-stage-report/1"


def checked(folder, entry, hashes):
    data = (folder / entry).read_bytes()
    require(
        hashlib.sha256(data).hexdigest() == hashes[entry],
        "changed report source: " + entry,
    )
    return data.decode("utf-8")


def page(label, source, title):
    return {"label": label, "title": title, "html": source}


def supplement(job, folder, kind, result_hash, review_hash, number):
    profile = kind == "profile"
    name = "profile.json" if profile else "stress.json"
    source = folder / name
    before = review.sha(source)
    if profile:
        if __package__:
            from . import stage_profile
        else:
            import stage_profile
        stage_profile.generate(job, folder)
        label = f"測線 {number}"
        title = "測線上の変位と位置別の履歴"
    else:
        mcc = kind == "mcc"
        stress.generate(job, folder, check=True, mcc=mcc)
        label = "修正 Cam Clay" if mcc else "応力経路"
        title = "降伏面と塑性体積ひずみ" if mcc else "有効応力と全応力の比較"
    record = review.read(source)
    require(
        record["result_sha256"] == result_hash
        and record["review_sha256"] == review_hash,
        "different stage review",
    )
    content = checked(folder, "index.html", record["files_sha256"])
    require(review.sha(source) == before, "supplement changed during export")
    return page(label, content, title)


def collect(job, *, stress_dir=None, mcc_dir=None, profiles=()):
    require(__debug__, "enable Python assertions")
    source = job / review.MANIFEST
    proof = review.sha(source)
    count = review.assemble(job, check=True)
    manifest = review.read(source)
    hashes = manifest["files_sha256"]
    digest = hashes[review.RESULT]
    section = review.payload(job / review.SECTION)
    diagnostic = review.payload(job / review.DIAGNOSTICS)
    contact = review.payload(job / review.JOINT) if review.JOINT in hashes else None
    mechanics = review.read(job / "stage-verification.json")
    rows = review.frame_summary(section, mechanics, contact)
    require(len(rows) == count, "inconsistent frame count")
    pages = []

    def include(key, label, title):
        pages.append(page(label, checked(job, key, hashes), title))

    include(review.SECTION, "断面図", "変位と有効応力を断面で確認")
    if contact is not None:
        include(review.JOINT, "接触面", "接触圧・開離・滑りの履歴")
    extra = []
    for kind, folder in (("stress", stress_dir), ("mcc", mcc_dir)):
        if folder is not None or (job / kind).exists():
            extra.append((kind, folder if folder is not None else job / kind))
    require(
        len({p.resolve() for p in profiles}) == len(profiles),
        "duplicate survey line",
    )
    extra.extend(("profile", folder) for folder in profiles)
    number = 0
    for kind, folder in extra:
        if kind == "profile":
            number += 1
        pages.append(supplement(job, folder, kind, digest, proof, number))
    include(review.DIAGNOSTICS, "試行履歴", "Newton 反復と棄却の理由")
    summary_csv = checked(job, review.TABLE, hashes)
    require(review.csv_bytes(rows) == summary_csv.encode(), "summary mismatch")
    downloads = {review.TABLE: summary_csv}
    body_table = ""
    if manifest["schema"] == "soil-fem-stage-review/2":
        mesh, _ = bodies.load_sources(job / "ground")
        quantities = bodies.summarize(mesh, section)
        body_table = bodies.render(quantities, [name for name, _ in rows], links=False)
        downloads[bodies.TABLE] = checked(job, bodies.TABLE, hashes)
        require(
            review.csv_bytes(quantities) == downloads[bodies.TABLE].encode(),
            "body table mismatch",
        )
    require(
        review.sha(source) == proof and review.sha(job / review.RESULT) == digest,
        "source changed during export",
    )
    return {
        "schema": SCHEMA,
        "result": digest,
        "review": proof,
        "solver": hashes[review.SOLVER],
        "frames": [{"name": name, **row} for name, row in rows],
        "attempts": {
            k: diagnostic[k] for k in ("accepted", "rejected", "verification")
        },
        "table": review.table(rows, contact is not None),
        "bodies": body_table,
        "pages": pages,
        "csv": downloads,
    }


def render(model):
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf8")
    marker = "__STAGE_MODEL__"
    require(template.count(marker) == 1, "invalid report template")
    payload = json.dumps(
        model, allow_nan=False, ensure_ascii=False, separators=(",", ":")
    )
    return template.replace(marker, payload.replace("<", "\\u003c")).encode()


def generate(job, output, *, check=False, **options):
    require(output.suffix.lower() == ".html", "use an HTML output filename")
    if not check:
        require(not output.exists(), "use a new output filename")
    model = collect(job, **options)
    content = render(model)
    if check:
        require(output.read_bytes() == content, "report differs from verified job")
    else:
        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open("xb") as stream:
            stream.write(content)
    return len(model["frames"]), len(model["pages"]) + 1


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument(
        "--profile",
        type=Path,
        action="append",
        default=[],
        help="verified survey folder (repeatable)",
    )
    cli.add_argument(
        "--stress-dir",
        type=Path,
        help="override job/stress with a verified stress export",
    )
    cli.add_argument(
        "--mcc-dir", type=Path, help="override job/mcc with a verified MCC export"
    )
    cli.add_argument(
        "--check", action="store_true", help="rebuild and compare to an existing report"
    )
    args = cli.parse_args()
    try:
        frames, pages = generate(
            args.job.resolve(),
            args.output.resolve(),
            check=args.check,
            profiles=args.profile,
            stress_dir=args.stress_dir,
            mcc_dir=args.mcc_dir,
        )
    except (ValueError, KeyError, TypeError, OSError) as exc:
        cli.error(str(exc))
    print(
        f"{'Checked' if args.check else 'Exported'} {frames} frames, {pages} views: {args.output}"
    )
