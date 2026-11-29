"""Recompose the fixed 10 nm image and compare axis-restricted diagnostic images."""
from pathlib import Path
import sys

import numpy as np

from material import OUT, P21, read, save

NM = 1.e9


def run(work):
    baseline = P21/"c02/both"
    step = read(baseline/"minus.json")["steps"][-1]
    replay = read(work/"minus.json")["steps"][-1]
    assert replay==step and step["step"]==833
    data = np.load(work/"axis-support.npz")
    np.savez_compressed(OUT/"c02/minus-833-supports.npz",**{k:data[k] for k in data})
    pair = np.load(baseline/"minus-833-pair.npz")
    c = np.load(baseline/"minus-833-direct.npz")["center_after_inverse_m"]*NM
    center,full = step["center_only_inverse_test"],step["inverse_test"]
    const = NM*(center["direct_center_remainder_m"]+full["force_guard_m"])+10*full["contraction_upper"]
    cn = np.linalg.norm(c)
    def calc(mid,rem,along,component):
        mid,rem,along,component = [NM*x for x in (mid,rem,along,component)]
        e = min(rem,np.linalg.norm(component))
        base = np.linalg.norm(c+mid)
        projected = np.sqrt(base**2+e**2+2*(cn*along+np.linalg.norm(mid)*e))
        scalar = base+rem
        vector = np.linalg.norm(abs(c+mid)+component)
        return dict(norm_support_nm=rem,positive_center_ray_support_nm=along,
            norm_squared_nm2=e**2,center_cross_term_nm2=2*cn*along,
            image_nm=const+(1+1e-9)*min(scalar,vector,projected))
    result = {axis:calc(data["mid"][d],s[0],s[1],data["component"][d])
              for d,(axis,s) in enumerate(zip(("x","y"),data["axes"],strict=True))}
    for d,axis in enumerate(("x","y")):
        result[axis]["negative_center_ray_support_nm"]=NM*data["axes"][d,2]
    result["xy"]=calc(pair["mid_action_m"],pair["remainder_m"],
        pair["center_direction_support_m"],pair["component_radius_m"])
    result["xy"]["negative_center_ray_support_nm"]=NM*float(data["opposite"])
    np.testing.assert_allclose(result["xy"]["image_nm"],NM*full["ball_image_upper_m"],rtol=1e-14)
    zero=NM*center["ball_image_upper_m"]
    for kept,removed in (("x","y"),("y","x")):
        result[kept]["standalone_image_increment_nm"]=result[kept]["image_nm"]-zero
        result[kept]["increment_given_other_nm"]=result["xy"]["image_nm"]-result[removed]["image_nm"]
        result[kept]["mean_marginal_increment_nm"]=0.5*(result[kept]["standalone_image_increment_nm"]+
                                                         result[kept]["increment_given_other_nm"])
    positive = read(P21/"c02/834-tight/plus.json")
    st=positive["steps"][-1]
    ct=st["center_only_inverse_test"]
    nominal_action=NM*(1+1e-9)*np.linalg.norm(np.load(P21/"c02/834-tight/plus-834-direct.npz")["center_after_inverse_m"])
    nominal=NM*ct["direct_center_remainder_m"]
    qr=10*ct["contraction_upper"]
    guard=NM*ct["force_guard_m"]
    image=NM*ct["ball_image_upper_m"]
    np.testing.assert_allclose(nominal_action+nominal+qr+guard,image,rtol=1e-14)
    excess=image-10
    pos=dict(image_nm=image,nominal_remainder_nm=nominal,contraction_times_radius_nm=qr,
        center_action_nm=nominal_action,roundoff_nm=guard,excess_nm=excess,
        maximum_nominal_remainder_at_equality_nm=nominal-excess,
        maximum_contraction_at_equality=(qr-excess)/10,
        required_fractional_reduction_remainder=excess/nominal,
        required_fractional_reduction_contraction=excess/qr,
        half_nominal_remainder_image_nm=image-nominal/2,half_contraction_image_nm=image-qr/2,
        history_image_nm=st["inverse_test"]["ball_image_upper_m"]*NM)
    save(OUT/"c02/summary.json",dict(negative_axes=result,negative_center_nm=zero,
        negative_handoff_radius_nm=NM*step["previous_radius_m"],positive_center=pos,
        positive_833_status="p21 diagnostic inclusion only",
        full_history_relative_upper={k:read(path)["full_history_relative_upper"] for k,path in
            (("minus",baseline/"minus.json"),("plus",P21/"c02/834-tight/plus.json"))}))


if __name__=="__main__":
    run(Path(sys.argv[1]))
