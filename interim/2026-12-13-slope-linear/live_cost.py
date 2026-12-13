"""Time a small geostatic column with and without periodic checkpoint replay."""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path
from time import perf_counter

EXAMPLES = Path(__file__).resolve().parents[2] / "examples"
MESH = EXAMPLES / "mc-column-mesh.json"
GROUND = EXAMPLES / "ground-geostatic-mc-column.json"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def case_bytes():
    config = json.loads((EXAMPLES / "stages-geostatic-column.json").read_bytes())
    cfg = config["settings"]
    cfg["initial_increment"] = 1 / 16
    cfg["linear_solver"]["options"].update(
        restart=2,
        ilut_after_restarts=1,
        ilut={"drop_tolerance": 0.001, "fill_limit": 20},
    )
    return (json.dumps(config, indent=2, allow_nan=False) + "\n").encode()


def run(root, driver):
    driver = driver.resolve(strict=True)
    root.mkdir(parents=True, exist_ok=False)
    case = root / "case.json"
    case.write_bytes(case_bytes())
    folder = root / "durable"
    digest = sha(driver)
    subprocess.run(
        [driver, "prepare-durable-stages-job", MESH, GROUND, case, "2", folder],
        check=True,
    )
    start = perf_counter()
    subprocess.run([driver, "run-stages-job", folder], check=True)
    elapsed = perf_counter() - start
    require(sha(driver) == digest, "binary changed")
    with (root / "timing.json").open("x", encoding="utf-8") as f:
        json.dump({"elapsed_seconds": elapsed, "binary": digest}, f, allow_nan=False)
    print(elapsed, flush=True)


def stable(value):
    if isinstance(value, dict):
        return {k: stable(v) for k, v in value.items() if k != "elapsed_seconds"}
    if isinstance(value, list):
        return [stable(v) for v in value]
    return value


def audit(path):
    timing = json.loads((path / "timing.json").read_bytes())
    folder = path / "durable"
    result = json.loads((folder / "result.json").read_bytes())
    status = json.loads((folder / "status.json").read_bytes())
    pointer = json.loads((folder / "recovery.json").read_bytes())
    identity = result["provenance"]
    require(
        identity["solver_binary_sha256"] == timing["binary"]
        and sha(folder / "solver/soil-fem-3d.exe") == timing["binary"]
        and (folder / "inputs/case.json").read_bytes() == case_bytes()
        and sha(folder / "inputs/mesh.json") == sha(MESH)
        and sha(folder / "inputs/ground.json") == sha(GROUND)
        and status["state"] == "succeeded"
        and result["complete"]
        and status["artifact_sha256"] == sha(folder / "result.json")
        and status["job_id"] == pointer["job_id"]
        and pointer["checkpoint_sha256"] == sha(folder / pointer["checkpoint"])
        and timing["elapsed_seconds"] > 0,
        "different column input or result",
    )
    events = [
        json.loads(line)
        for line in (folder / "progress.jsonl").read_bytes().splitlines()
    ]
    require(
        len(events) == status["progress_events"]
        and all(
            v["sequence"] == i + 1 and v["job_id"] == status["job_id"]
            for i, v in enumerate(events)
        ),
        "different progress",
    )
    rows = [v["progress"] for v in events]
    solves = [v["linear_solve"] for v in rows if v["kind"] == "linear_solved"]
    info = {
        **timing,
        "job": status["job_id"],
        "generations": pointer["generation"],
        "accepted": sum(r["kind"] == "accepted" for r in rows),
        "events": len(rows),
        "solves": len(solves),
        "switched": sum(s["method"] == "csr_gmres_ilu0_then_ilut" for s in solves),
    }
    require(
        info["generations"] > 2 and info["switched"] > 0, "insufficient test coverage"
    )
    del identity["solver_binary_sha256"]
    return info, stable([result, rows])


def compare(args):
    old, x = audit(args.root / "original")
    new, y = audit(args.root / "live")
    require(old["binary"] != new["binary"] and x == y, "different result or events")
    data = {
        "original": old,
        "live": new,
        "seconds_ratio": old["elapsed_seconds"] / new["elapsed_seconds"],
        "same_result_and_progress_without_binary_and_times": True,
        "normalized_sha256": hashlib.sha256(
            json.dumps(x, sort_keys=True, allow_nan=False).encode()
        ).hexdigest(),
    }
    if args.check:
        require(json.loads(args.output.read_bytes()) == data, "different comparison")
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as stream:
            print(json.dumps(data, indent=2, allow_nan=False), file=stream)
    print(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    cli = parser.add_subparsers(dest="mode", required=True)
    for key in ("original", "live"):
        cli.add_parser(key).add_argument("driver", type=Path)
    check = cli.add_parser("compare")
    check.add_argument("output", type=Path)
    check.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.mode == "compare":
        compare(args)
    else:
        run(args.root / args.mode, args.driver)
