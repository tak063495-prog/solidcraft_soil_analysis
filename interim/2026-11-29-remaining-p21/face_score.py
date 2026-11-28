"""Recover the four image bounds and isolate their interaction on the nm scale."""
import json
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
P20=HERE.with_name("2026-11-28-remaining-p20")/"c02"


def row(folder,sign,step):
    result=json.loads((folder/f"{sign}.json").read_text())
    r=next(r for r in result["steps"] if r["step"]==step)
    test=r["inverse_test"]
    return dict(radius_nm=r["previous_radius_m"]*1e9,
        center_nm=r["center_only_inverse_test"]["ball_image_upper_m"]*1e9,
        image_nm=test["ball_image_upper_m"]*1e9,excess_nm=test["ball_image_upper_m"]*1e9-10,
        contraction=test["contraction_upper"],included=r["included"],
        consecutive=result["consecutive"],total=result["total"],full_history_relative_upper=result["full_history_relative_upper"])


def alternate_support(folder,step):
    stem=f"plus-{step}"
    r=next(r for r in json.loads((folder/"plus.json").read_text())["steps"] if r["step"]==step)
    v=r["inverse_test"]
    center=r["center_only_inverse_test"]
    with np.load(folder/f"{stem}-direct.npz") as f:
        c=f["center_after_inverse_m"]
    with np.load(folder/f"{stem}-pair.npz") as f:
        mid,comp,rem,along=(f[k] for k in ("mid_action_m","component_radius_m","remainder_m","center_direction_support_m"))
    norm=np.linalg.norm
    def image(rem,along):
        e=min(rem,norm(comp))
        b=min(norm(c+mid)+rem,norm(abs(c+mid)+comp),np.sqrt(norm(c+mid)**2+e**2+2*(norm(c)*along+norm(mid)*e)))
        return (b*(1+1e-9)+center["direct_center_remainder_m"]+v["force_guard_m"]+v["contraction_upper"]*1e-8)*1e9
    np.testing.assert_allclose(image(rem,along),v["ball_image_upper_m"]*1e9,rtol=2e-14)
    with np.load(folder/f"{stem}-pair-original-support.npz") as f:
        return image(f["rem"],f["along"])


def effects(table):
    b,r,d,both=[table[key]["excess_nm"] for key in ("p20","radius","directions","both")]
    return dict(radius_alone_nm=r-b,directions_alone_nm=d-b,both_nm=both-b,
        directions_after_radius_nm=both-r,radius_after_directions_nm=both-d,interaction_nm=both-r-d+b)


def run(out):
    summary={}
    for s in ("minus","plus"):
        table={k:row(f,s,833) for k,f in (("p20",P20),*((k,out/k) for k in ("radius","directions","both")))}
        assert table["both"]["radius_nm"]==table["radius"]["radius_nm"]<table["p20"]["radius_nm"]
        np.testing.assert_allclose(table["directions"]["radius_nm"],table["p20"]["radius_nm"],rtol=2e-14)
        summary[s+"-833"]=dict(cases=table,change_in_signed_excess=effects(table))
    table={}
    for k,base,d in (("directions","p20","834-original-radius"),("both","radius","834-tight")):
        folder=out/d
        actual=row(folder,"plus",834)
        table[k]=actual
        upper=alternate_support(folder,834)
        table[base]=dict(radius_nm=actual["radius_nm"],center_nm=actual["center_nm"],
                         image_nm=upper,excess_nm=upper-10,included=bool(actual["contraction"]<1 and upper<10))
    assert table["both"]["radius_nm"]<table["directions"]["radius_nm"]
    summary["plus-834"]=dict(cases={("incoming" if k=="p20" else k):v for k,v in table.items()},
                              change_in_signed_excess=effects(table))
    (out/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    run(Path(sys.argv[1]))
