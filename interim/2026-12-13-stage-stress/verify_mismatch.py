"""Check that conflicting local copies fail without altering the original job."""

import argparse
import copy
import json
import sys
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from stage_stress import EFFECTIVE, PORE, extract, generate, review


@contextmanager
def rejected(expected):
    try:
        yield
    except ValueError as exc:
        if expected not in str(exc):
            raise
        print("detected", expected)
        return
    raise RuntimeError("expected rejection of " + expected)


def verify(job, work):
    paths, records, _, _ = review.verified_inputs(job)
    mesh = review.read(job / paths["mesh.json"])
    run = review.read(job / review.RESULT)

    def validate(case):
        extract(case, mesh, job / "results", records[review.RESULT])

    validate(run)
    for label in (
        "positions",
        "weights",
        "effective stress",
        "void ratio",
        "cell materials",
        "pore pressure",
        "active element set",
    ):
        changed = copy.deepcopy(run)
        state = changed["frames"][1]["state"]
        material = state["material_states"][0]
        point = changed["integration_points"][0]
        if label == "positions":
            point["position_m"][0] += 0.01
        elif label == "weights":
            point["weight_m3"] *= 2
        elif label == "effective stress":
            material[EFFECTIVE][5] += 1
        elif label == "void ratio":
            material["void_ratio"] += 0.1
        elif label == "cell materials":
            state["element_material_ids"][0] += 1
        elif label == "pore pressure":
            state[PORE][0] += 1
        else:
            state["active_elements"][0] = False
        with rejected("VTU mismatch: " + label):
            validate(changed)
    with TemporaryDirectory(dir=work) as t:
        folder = Path(t) / "応力 paths"
        generate(job, folder)
        for name in ("stress.csv", "index.html", "stress.json"):
            f = folder / name
            raw = f.read_bytes()
            if name.endswith(".json"):
                data = json.loads(raw)
                data["result_sha256"] = "0" * 64
                f.write_text(json.dumps(data), encoding="utf8")
                error = "inventory changed"
            else:
                f.write_bytes(raw + b" ")
                error = "changed output: " + name
            with rejected(error):
                generate(job, folder, check=True)
            f.write_bytes(raw)
        print("restored", generate(job, folder, check=True))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("job", type=Path)
    p.add_argument("work", type=Path)
    args = p.parse_args()
    verify(args.job, args.work)
