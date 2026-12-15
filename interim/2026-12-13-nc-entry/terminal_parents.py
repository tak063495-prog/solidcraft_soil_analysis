"""Locate genuine failed P20 starts in the retained parents; never advance a path."""

import argparse
import gzip
import json
import subprocess
from pathlib import Path

from build_batch import BINARY, DRIVER, REVISION
from entry import (
    INTERIM,
    P19,
    P20,
    bind,
    capture_rows,
    encode,
    load_parent,
    parent_hash,
    pinned,
    records,
    require,
    sha,
    target_ids,
)
from first_batch import dispatch
from parent_archive import Archive, publish, verify

TRIALS = (1997, 1998)
SERIES = (
    "ordinary-named",
    "ordinary-serialized",
    "predicted-named",
    "predicted-serialized",
)
ERROR = "material update failed: midpoint local line search failed"
SHA_END = {
    1997: "f949b6648c6c3f280704d652112e803332c902448fd64a10cf19c70c53d1a84f",
    1998: "937883c79e38ad23c2dc1c37cc83dad7f379d0c61ad768a23dfb040003749ced",
}


def failure(point):
    return f'Error: "active point {point}, tangent: {ERROR}"\n'


def identify(ledger):
    require(list(ledger) == list(range(1407, 2001)), "missing trials")
    last = {}
    stops = {272: [], 351: []}
    names = {}
    for t, (start, end) in ledger.items():
        path = start["path"]
        require(
            start["event"] == "start"
            and end["event"] == "verdict"
            and start["total"] == end["total"] == t
            and path == end["path"]
            and path in SERIES,
            "mispaired paths",
        )
        before = (
            start["parent_hash"],
            start["lambda_before"],
            start["predictor_secant_lambda"],
            start["arc_m"],
        )
        if path in last:
            require(before == last[path], "broken parent chain")
        else:
            require(
                start["arc_m"] == 0 and t == 1407 + SERIES.index(path),
                "unexpected initial arc",
            )
        after = (
            end["end_hash"],
            end["lambda_after"],
            end["secant_lambda_after"],
            end["arc_m"],
        )
        if end["accepted"] is True:
            require(
                after[0] != before[0]
                and after[3] > before[3]
                and end["reason"] is None,
                "unexpected accepted step",
            )
        else:
            require(
                end["accepted"] is False
                and before == after
                and end["delta_lambda"] == 0
                and end["iterations"] == [{"repartition": 4}],
                "not an initial material rejection",
            )
            point = next((p for p in stops if end["reason"] == failure(p)), None)
            require(point is not None, "unknown rejection")
            stops[point].append(t)
        last[path] = after
        names.setdefault((path, start["parent_hash"]), []).append(t)
    require(
        stops[272] == target_ids(ledger) and len(stops[351]) == 154,
        "different rejected trials",
    )
    found = {}
    for index, name in enumerate(SERIES):
        for file, digest in (
            (P19 / (name + "-next.json.gz"), ledger[1407 + index][0]["parent_hash"]),
            (P20 / (name + "-end.json.gz"), last[name][0]),
        ):
            parent = load_parent(file)
            require(
                parent_hash(parent) == parent["state_hash"] == digest,
                "wrong saved state",
            )
            for t in names.get((name, digest), []):
                require(t not in found, "ambiguous archived parent")
                bind(ledger[t][0], parent)
                found[t] = str(file.relative_to(INTERIM).as_posix())
    require(
        sorted(found) == [1407, 1408, 1409, 1410, *TRIALS]
        and [t for t in stops[351] if t in found] == list(TRIALS)
        and not set(found).intersection(stops[272]),
        "unexpected inventory",
    )
    return {
        "starts": len(ledger),
        "accepted": len(ledger) - sum(map(len, stops.values())),
        "matched_files": {str(t): found[t] for t in sorted(found)},
        "rejected": {str(k): len(v) for k, v in stops.items()},
        "matched_rejections": {
            str(k): [t for t in v if t in found] for k, v in stops.items()
        },
    }


def terminal(t, start):
    require(
        t in TRIALS
        and t == start["total"]
        and start["path"] == SERIES[2:][TRIALS.index(t)],
        "wrong terminal series",
    )
    path = P20 / (start["path"] + "-end.json.gz")
    raw = path.read_bytes()
    require(sha(raw) == SHA_END[t], "changed terminal archive")
    parent = json.loads(gzip.decompress(raw))
    bind(start, parent)
    require(parent["next_width"] == start["width_m"], "mismatched trial width")
    return parent


def references():
    rows = {t: [] for t in TRIALS}
    for line in gzip.decompress(pinned(P20 / "point351.jsonl.gz")).splitlines():
        r = json.loads(line)
        if r["total"] in rows:
            rows[r["total"]].append(r["trace"])
    require(all(len(v) == 34 for v in rows.values()), "incomplete point 351 history")
    return rows


def entries(geom, ledger):
    refs = references()
    for t in TRIALS:
        start, end = ledger[t]
        parent = terminal(t, start)
        require(
            end["accepted"] is False
            and end["reason"] == failure(351)
            and end["end_hash"] == start["parent_hash"]
            and end["iterations"] == [{"repartition": 4}],
            "wrong terminal verdict",
        )
        data = capture_rows(geom, parent, start, end, list(range(1296)))
        item = data[351]["request"]
        require(
            refs[t][0] == {"count": 1, "evaluation": 351, "strain": item["strain"]}
            and item["count"] == 1
            and refs[t][1] == {"count": 1, "substep": 0, "tangent": True},
            "different P20 material input",
        )
        yield t, parent, data


def report(path, summary, check):
    raw = (json.dumps(summary, allow_nan=False, indent=2) + "\n").encode()
    if check:
        require(path.read_bytes() == raw, "changed audit report")
    else:
        publish(path, raw)


def new_directory(folder):
    require(
        folder.resolve().is_relative_to((INTERIM.parent / "runs").resolve()),
        "use runs/",
    )
    folder.mkdir()


def replay(inputs, build, folder, output, check):
    ledger = records()
    inventory = identify(ledger)
    binary = build / BINARY
    meta = json.loads((build / "build.json").read_bytes())
    require(
        meta
        == {"source": REVISION, "driver": DRIVER, "binary": sha(binary.read_bytes())},
        "unexpected batch solver",
    )
    if not check:
        require(not output.exists(), "use a new report")
        new_directory(folder)
    else:
        require(folder.is_dir(), "missing replay")
    archive = Archive(
        inputs, folder, list(SERIES[2:]), [272, 351], record_response=True
    )
    results = []
    for t, parent, rows in entries(archive.geom, ledger):
        start, end = ledger[t]
        if not check:
            child = dispatch(archive, binary, parent, start)
            require(
                child.returncode == 1
                and child.stdout == b""
                and child.stderr == end["reason"].encode(),
                "unexpected material result",
            )
        expected = subprocess.CompletedProcess([binary], 1, b"", end["reason"].encode())
        data, ready = verify(archive.geom, folder, start, end, result=expected)
        require(
            ready
            and encode(data["parent"]) == encode(parent)
            and data["rows"] == [rows[272], rows[351]],
            "changed first request",
        )
        results.append(
            {
                "trial": t,
                "series": start["path"],
                "parent": start["parent_hash"],
                "width_m": start["width_m"],
                "batch_sha256": data["batch_sha256"],
                "inputs": len(rows),
                "entry_351": rows[351],
                "exit_code": expected.returncode,
                "stderr": end["reason"],
            }
        )
        print(t, start["path"], start["width_m"], "rejected at 351")
    require(sha(binary.read_bytes()) == meta["binary"], "executable changed")
    report(
        output,
        {
            "inventory": inventory,
            "batch": meta,
            "results": results,
            "global_trials_added": 0,
            "cumulative_global_trials": 2000,
        },
        check,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("inputs", "build", "folder", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    replay(a.inputs, a.build, a.folder, a.output, a.check)
