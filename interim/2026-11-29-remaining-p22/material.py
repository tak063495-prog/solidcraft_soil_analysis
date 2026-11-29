"""Shared material-only replay, always from a measured parent or an explicitly predicted state."""
import json
import os
from pathlib import Path
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = Path(os.environ.get("P22_RESULTS", HERE))
P21 = HERE.with_name("2026-11-29-remaining-p21")
P20 = HERE.with_name("2026-11-28-remaining-p20")
P18 = HERE.with_name("2026-11-28-remaining-p18")
P7 = HERE.with_name("2026-11-26-remaining-p7")


def read(path):
    return json.loads(path.read_text())


def save(path, value):
    path.write_text(json.dumps(value,indent=2,allow_nan=False)+"\n")


def local(work, system, parents, targets, *, history_bisection=False):
    command = work/"probe/target/release/examples/local_path"
    control = system["global_step_control"]["path_error"]
    def minimum(parent):
        base = control["minimum_contact_substeps"]
        if history_bisection and control["contact_history_bisection"]:
            offset = (parent.get("birth") or {}).get("elastic_offset_m", [0.,0.,0.])
            gap = np.dot(np.subtract(parent["jump_m"],offset),parent["normal"])
            if parent["accumulated_plastic_slip_m"] > 0 or gap > 0:
                return max(8,base)
        return base
    records = [dict(material=system["joints"][0]["material"],parent=p,target=list(t),
        maximum_increment=system["maximum_increment_m"],
        minimum_count=minimum(p))
        for p,t in zip(parents,targets,strict=True)]
    proc = subprocess.run([command], input="".join(json.dumps(r)+"\n" for r in records),
                          text=True, capture_output=True)
    if proc.returncode:
        raise RuntimeError(proc.stderr)
    rows = list(map(json.loads,proc.stdout.splitlines()))
    assert len(rows)==len(records)
    return rows


def check_endpoint(actual, replay):
    assert actual == replay, [k for k in actual if actual[k] != replay[k]]
