"""Check a single explicit retry and independently difference primal stress updates."""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
from batch import ORDER, STRESS, require, save, scaled, sha, validate
from study import load, payload, peak

WIDTHS = (2e-7, 2e-8, 2e-9, 2e-10)
FACTORS = (2, 64)


def perturbed(items, h):
    for item in items:
        for j in range(6):
            for sign in (1, -1):
                strain = item["strain"].copy()
                strain[j] += sign * h
                yield dict(item, strain=strain, id=f"{item['id']}/{j}/{sign}")


def receive(path, cases, mode, exe):
    data = payload(cases)
    if exe is not None:
        raw = subprocess.check_output([exe, mode], input=data)
        with path.open("xb") as stream:
            stream.write(raw.replace(b"\r\n", b"\n"))
    raw = path.read_bytes()
    lines = raw.splitlines()
    require(raw.endswith(b"\n") and len(lines) == len(cases), "incomplete probe")
    rows = []
    for i, (case, line) in enumerate(zip(cases, lines, strict=True)):
        r = json.loads(line)
        require(
            r.pop("id") == case["id"]
            and r.pop("point") == case["point"]
            and r["event"] == "end"
            and r.pop("index") == i,
            "different probe input",
        )
        rows.append(r)
    return rows, {"inputs": hashlib.sha256(data).hexdigest(), "outputs": sha(path)}


def retry(calls, results, rows):
    retried = []
    for i, ((case, error), row) in enumerate(zip(calls, rows, strict=True)):
        attempts = [{"count": case["count"], "error": error}]
        f = 1
        if error is not None:
            f = 2
            attempts.append(
                {"count": 2 * case["count"], "error": results[2][i]["error"]}
            )
            retried.append(case["id"])
        require(row.get("attempts") == attempts, "unexpected retry")
        require(
            dict(results[f][i], attempts=attempts) == dict(row, index=i),
            "different update or tangent",
        )
    return {
        "requests": len(rows),
        "retried": retried,
        "errors": sum(r["error"] is not None for r in rows),
    }


def difference(stresses, tangent, h):
    # ORDER is column-major, so the first axis here is the strain component.
    stress = np.asarray(stresses).reshape(6, 2, 6)
    fd = (stress[:, 0, :] - stress[:, 1, :]) / (2 * h)
    err = np.abs(fd - np.asarray(tangent).reshape(6, 6))
    norm = np.linalg.norm(fd)
    require(
        np.isfinite(norm) and norm > 0 and np.isfinite(err).all(),
        "invalid central difference",
    )
    return float(np.max(err / (1 + np.abs(fd)))), float(np.linalg.norm(err) / norm)


def assess(calls, indices, level, cases, rows, h):
    require(len(cases) == len(rows) == len(indices) * 12, "incomplete axes")
    changed = []
    failed = {}
    elements = {}
    frobenius = {}
    passed = []
    for k, i in enumerate(indices):
        center = level[i]
        key = calls[i][0]["id"]
        if center["error"] is not None:
            failed[key] = center["error"]
            continue
        stresses = []
        for j in range(k * 12, (k + 1) * 12):
            case, r = cases[j], rows[j]
            require(ORDER not in r, "expected primal stress")
            state = validate(case, r, primal=True)
            if state is None:
                failed[case["id"]] = r["error"]
                continue
            if r["update"]["plastic_substeps"] != center["update"]["plastic_substeps"]:
                changed.append(case["id"])
            stresses.append(r["update"]["state"][STRESS])
        if len(stresses) == 12:
            elements[i], frobenius[i] = difference(stresses, center[ORDER], h)
            if elements[i] < 1e-6 and frobenius[i] < 2e-8:
                passed.append(i)
    return {
        "width": h,
        "evaluated": len(elements),
        "failed": failed,
        "plastic_count_changes": changed,
        "element_passes": sum(v < 1e-6 for v in elements.values()),
        "frobenius_passes": sum(v < 2e-8 for v in frobenius.values()),
        "both": len(passed),
        "max_element": peak(elements, calls),
        "max_relative_frobenius": peak(frobenius, calls),
        "unmet_ids": [calls[i][0]["id"] for i in indices if i not in passed],
    }


def audit(folder, work, exe=None):
    calls, results, _ = load(folder)
    if exe is not None:
        work.mkdir(parents=True)
        save(work / "binary.json", {"sha256": sha(exe)})
    binary = json.loads((work / "binary.json").read_bytes())
    pairs = {}
    actual, pairs["retry"] = receive(
        work / "retry.jsonl", scaled(calls, 1), "--retry-once", exe
    )
    retried = retry(calls, results, actual)
    indices = [i for i, (_, error) in enumerate(calls) if error is not None]
    metrics = {}
    for factor in FACTORS:
        items = scaled([calls[i] for i in indices], factor)
        metrics[str(factor)] = []
        for h in WIDTHS:
            key = f"{factor}-{h}"
            cases = list(perturbed(items, h))
            rows, pairs[key] = receive(work / f"{key}.jsonl", cases, "--primal", exe)
            measurement = assess(calls, indices, results[factor], cases, rows, h)
            metrics[str(factor)].append(measurement)
            print(
                factor,
                h,
                measurement["both"],
                measurement["max_element"],
                measurement["max_relative_frobenius"],
                flush=True,
            )
    require(exe is None or binary == {"sha256": sha(exe)}, "changed binary")
    return {
        "binary": binary,
        "manifest_sha256": sha(folder / "manifest.json"),
        "digests": pairs,
        "retry": retried,
        "central_difference": metrics,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--exe", type=Path, help="omit to audit saved rows")
    a = p.parse_args()
    save(a.output, audit(a.folder, a.work, a.exe.resolve() if a.exe else None))
