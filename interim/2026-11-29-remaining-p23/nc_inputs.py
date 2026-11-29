"""Locate the rejected parents in tracked NC archives without advancing a material or global path."""
from destination import OUT
import gzip
import hashlib
import json
import subprocess
import re

import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
P22 = HERE.with_name("2026-11-29-remaining-p22")
ROOT = HERE.parents[1]


def main():
    audit = json.loads((P22/"nc/input-audit.json").read_text())
    stops = {r["parent_hash"]:dict(trial=r["trial"],series=r["series"],half_trial=r["accepted_trial"],
                                   parent_hash=r["parent_hash"],hits=[]) for r in audit["stops"]}
    assert len(stops)==10
    p20 = HERE.with_name("2026-11-28-remaining-p20")
    for line in (p20/"nc/global.jsonl").read_text().splitlines():
        trial = json.loads(line)
        key = trial.get("parent_hash")
        if key in stops and trial["total"]==stops[key]["trial"]:
            stops[key]["load"] = trial["lambda_before"]
    paths = subprocess.check_output(["git","ls-files","interim"],cwd=ROOT,text=True).splitlines()
    scanned = []
    checkpoints = []
    for path in paths:
        p = ROOT/path
        if "/nc/" not in path or HERE in p.parents:
            continue
        if p.suffix in (".npy",".npz"):
            values = np.load(p,allow_pickle=False)
            if p.suffix==".npz":
                with values:
                    arrays = {k:list(values[k].shape) for k in values.files}
            else:
                arrays = {"array":list(values.shape)}
            scanned.append(dict(file=path,arrays=arrays,matching_parent_hashes=[]))
            continue
        if not any(path.endswith(s) for s in (".json",".json.gz",".jsonl",".jsonl.gz",".csv",".md")):
            continue
        with (gzip.open(p,"rb") if path.endswith(".gz") else p.open("rb")) as f:
            raw = f.read()
        found = [key for key in stops if key.encode() in raw]
        if path.endswith((".json",".json.gz")) and b'"active_material_states"' in raw:
            obj = json.loads(raw)
            if isinstance(obj,dict) and "active_material_states" in obj:
                digest = None
                if "secant" in obj:
                    parts = [obj[k] for k in ("active_material_states","load","secant","displacement_m")]
                    digest = hashlib.sha256(json.dumps(parts,separators=(",",":"),allow_nan=False).encode()).hexdigest()
                    assert obj.get("state_hash",digest)==digest
                checkpoints.append(dict(file=path,hash=digest,load=obj["load"],keys=sorted(obj)))
        for key in found:
            stops[key]["hits"].append(path)
        with p.open("rb") as stream:
            digest = hashlib.file_digest(stream,"sha256").hexdigest()
        scanned.append(dict(file=path,sha256=digest,
                            matching_parent_hashes=found))
    assert not any(r["hash"] in stops for r in checkpoints)
    for r in stops.values():
        r["checkpoints_with_same_load"] = [c["file"] for c in checkpoints if c["load"]==r["load"]]
        assert not r["checkpoints_with_same_load"]
    assert all(any(p.endswith("/global.jsonl") for p in r["hits"]) for r in stops.values())
    sources = {}
    anchors = {
        "2026-11-28-remaining-p20/nc.py":["prior.digest(parent)","reshape(-1,6)[351]","P16_STRAIN=",
            "if trace.exists():","p.unlink(missing_ok=True)","active_material_states=p[0]"],
        "2026-11-28-remaining-p16/nc_instrument.py":["index==351","iteration == 0","matrix","rhs"],
        "2026-11-28-remaining-p16/compensate.py":["schur"],
    }
    for path,terms in anchors.items():
        p = HERE.parent/path
        lines = p.read_text().splitlines()
        sources[path]={term:next(i for i,s in enumerate(lines,1) if term in s) for term in terms}
    pattern = re.compile(r"point[-_]?272|p20-(?:"+"|".join(str(r["trial"]) for r in stops.values())+r")-(?:trace|check)",re.I)
    named = [p for p in paths if pattern.search(p) and not p.startswith(str(HERE.relative_to(ROOT))+"/")]
    assert not named
    result = dict(tracked_trial_specific_filenames=named,stops=list(stops.values()),scanned=scanned,checkpoint_headers=checkpoints,producer_lines=sources,
        recovered_complete_inputs=0,global_trials_added=0,material_trials_added=0,cumulative=2000,
        rtol=5e-9,atol=1e-14)
    (OUT/"nc/recovery.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
