"""Distinguish a load fold from a failed Newton solve at a reachable target."""

import json
import sys
from pathlib import Path

import numpy as np
from branch_trace import read, setup
from evidence import certify, sha


def fixed(root, key, receipt, index=1, previous=None):
    job = root / key
    folder = root / ("fixed" + key if index == 1 else f"step{key}-{index}")
    result = read(folder / "report.json")
    assert result["source"] == receipt["artifact"]
    assert (
        result["origin"] == receipt["accepted"] + (index - 1) * 2**-22
        and result["target"] == receipt["attempted"] + (index - 1) * 2**-22
    )
    if previous is not None:
        assert result["previous"] == previous["snapshot"]
        assert result["driver"] == previous["driver"]
    probes = result.pop("probes")
    assert all(
        0 < r["step"] <= 0.008
        and r["force"] <= 1e-11
        and r["arc"] <= 1e-12
        and r["linear"] <= 1e-10
        and r["max_strain"] <= 0.02
        for r in probes
    )
    result.update(
        record=sha(folder / "report.json"),
        samples=len(probes),
        maximum=max(r["progress"] for r in probes),
    )
    if result["outcome"] == "turned_below_target":
        assert result["maximum"] < result["target"]
        assert probes[-1]["progress"] < probes[-2]["progress"]
        assert not (folder / "fixed.json").exists()
    else:
        assert (
            result["outcome"] == "equilibrium"
            and sha(folder / "fixed.json") == result["snapshot"]
        )
        candidate = read(folder / "fixed.json")
        assert (
            candidate["progress"] == result["target"]
            and abs(probes[-1]["progress"] - result["target"]) < 5e-13
        )
        check = setup(job)[-1]
        assert check(candidate["progress"], candidate["active_states"]) <= 1e-11
        assert candidate["force"] <= 1e-11 and candidate["reassembled"] <= 1e-11
    return result


def numerical(data):
    """Discard wall clock measurements only when comparing two replays."""
    if isinstance(data, dict):
        return {k: numerical(v) for k, v in data.items() if k != "elapsed_seconds"}
    if isinstance(data, list):
        return [numerical(v) for v in data]
    return data


def replay(root):
    job = root / "q4"
    old = read(job / "incomplete.json")
    new = read(root / "predicted.json")
    source = read(root / "fixedq4/fixed.json")
    for name in [
        "case",
        "ground",
        "integration_points",
        "geostatic",
        "excavation_audits",
        "frames",
    ]:
        assert numerical(old[name]) == numerical(new[name]), name
    for name in ["mesh_sha256", "case_sha256", "ground_sha256"]:
        assert old["provenance"][name] == new["provenance"][name]
    idx = len(old["attempts"]) - 1
    assert numerical(old["attempts"][:idx]) == numerical(new["attempts"][:idx])
    trial = new["attempts"][idx]
    for k in ["stage", "progress_from", "progress_to"]:
        assert trial[k] == old["attempts"][idx][k]
    assert not old["attempts"][idx]["accepted"]
    assert all(
        s["accepted"] or s["committed_state_unchanged_on_rejection"]
        for s in new["attempts"]
    )
    assert all(
        s["relative_force_residual"] <= 1e-8 for s in new["attempts"] if s["accepted"]
    )
    assert all(
        s["true_relative_residual"] <= 1e-10
        for a in new["attempts"]
        for s in a["linear_solves"]
    )
    last = new["last_committed"]
    assert last["joints"] == old["last_committed"]["joints"]
    mesh = read(job / "inputs/mesh.json")
    active = last["active_elements"]
    points = mesh["quadrature_order"] ** 3
    live = []
    for i, yes in enumerate(active):
        sl = slice(points * i, points * (i + 1))
        if yes:
            live.extend(last["material_states"][sl])
        else:
            assert (
                last["material_states"][sl]
                == old["last_committed"]["material_states"][sl]
            )
    x = last["stage_progress"]
    check = setup(job)[-1]
    residual = check(x, live)
    geometry = certify(mesh, active, last["displacement_m"])
    assert geometry["orientation"] == "positive"
    release = (1 - x) * np.array(new["excavation_audits"][0]["initial_holding_load_kn"])
    np.testing.assert_allclose(
        release.ravel(), last["excavation_release_load_kn"], rtol=0, atol=3e-12
    )
    if trial["accepted"]:
        assert x >= source["progress"]
    result = {
        "source": sha(job / "incomplete.json"),
        "artifact": sha(root / "predicted.json"),
        "solver": new["provenance"]["solver_binary_sha256"],
        "identical_prefix": idx,
        "accepted": trial["accepted"],
        "target": trial["progress_to"],
        "iteration": trial["newton_iterations"],
        "target_force": trial["relative_force_residual"],
        "last": x,
        "reassembled": residual,
        "release": float(np.linalg.norm(release)),
        "complete": new["complete"],
        "reason": new["failure_reason"],
        "geometry": geometry,
    }
    if x == source["progress"]:
        result["max_nodal_seed_correction_m"] = float(
            np.linalg.norm(
                np.array(last["displacement_m"]) - source["displacement_m"], axis=1
            ).max()
        )
    return result


def verify(root, prior, record, output):
    from audit import turning

    if not __debug__:
        raise RuntimeError("checks require assertions")
    jobs = read(record)["jobs"]
    rows = {}
    for k in ("replica", "q4", "q5"):
        folder = prior / "peak10" if k == "replica" else root / ("turn" + k)
        if k == "q5":
            prefix = (folder / "points.jsonl").read_bytes()
            folder = root / "turnq5long"
            assert len(prefix.splitlines()) == 110 and (
                folder / "points.jsonl"
            ).read_bytes().startswith(prefix)
        summary = turning(folder)
        assert summary["det_change"] and summary["max_force"] <= 1e-11
        assert summary["peak"] > jobs[k]["accepted"]
        # The first run uses a finer reference continuation at 27 points.
        start = fixed(root, k, jobs[k])
        rows[k] = {"moving_plane": summary, "single_step": start, "further": []}
        step = start
        for index in range(2, 5):
            if step["outcome"] != "equilibrium":
                break
            step = fixed(root, k, jobs[k], index, step)
            rows[k]["further"].append(step)
        assert step["outcome"] == "turned_below_target"
    rows["replay"] = replay(root)
    output.write_text(
        json.dumps(rows, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    verify(*map(Path, sys.argv[1:]))
