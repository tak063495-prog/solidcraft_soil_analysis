"""Rebuild only the archived terminal increment's geometry and fixed inverse."""
from destination import OUT
import importlib.util
import json
import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
P21 = HERE.with_name("2026-11-29-remaining-p21")
spec = importlib.util.spec_from_file_location("p21_face", P21/"face.py")
proof = importlib.util.module_from_spec(spec)
spec.loader.exec_module(proof)
chain = proof.p16.chain
loc = chain.loc


def load(sign, step):
    folder = P21/"c02"/{"minus":"both", "plus":"834-tight"}[sign]
    def archive(kind):
        with np.load(folder/f"{sign}-{step}-{kind}.npz") as z:
            return dict(z)
    rows = json.loads((folder/f"{sign}.json").read_text())
    row = rows["steps"][-1]
    assert row["step"] == step
    hist = archive("history")
    original, _, gains, law, data = chain.face.setup(sign)
    mask = np.zeros(len(gains), bool)
    mask[hist["parent"]] = True
    mesh, parent = loc.refine(original, mask)
    selected = mask[parent]
    np.testing.assert_array_equal(parent[selected], hist["parent"])
    os.environ["P11_TEST_WEIGHT"] = "1"
    red = chain.face.Reduction(mesh, np.concatenate([r[-2] for r in mesh]))
    kt, kn, mu = [law[k] for k in ("tangential_stiffness_kpa_m","normal_stiffness_kpa_m","friction_coefficient")]
    A, ix = proof.p18.p15.fixed_inverse(red, kn, kt)
    direct = archive("direct")
    np.testing.assert_allclose(A@direct["center_kn"].ravel()[red.free],
                               direct["center_after_inverse_m"],rtol=0,atol=2e-22)
    def expand(key):
        values = hist[key]
        full = np.zeros((2,len(parent),2))
        full[:,selected] = values
        return full
    return SimpleNamespace(row=row,hist=hist,parent=parent,selected=selected,mesh=mesh,red=red,
        kt=kt,kn=kn,mu=mu,A=A,ix=ix,direct=direct,expand=expand,u=data["u"][rows["start"]-1:step],
        radii=[rows["start_radius_m"]]+[r["certified_radius_m"] for r in rows["steps"][:-1]],
        pair=archive("pair"), leaves=archive("leaves"))


def image(center, action, rem, component, along):
    base = center+action
    err = min(rem, np.linalg.norm(component))
    cross = np.linalg.norm(center)*along + np.linalg.norm(action)*err
    return min(np.linalg.norm(base)+rem,np.linalg.norm(abs(base)+component),
               np.sqrt(np.linalg.norm(base)**2 + err**2 + 2*cross))


def save(name, obj):
    (OUT/"c02"/name).write_text(json.dumps(obj, indent=2, allow_nan=False)+"\n")
