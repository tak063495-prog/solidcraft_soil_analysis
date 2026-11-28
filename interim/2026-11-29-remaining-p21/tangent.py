"""Elastic bulk and the one-sided loading tangent of the committed Coulomb branch."""
import json
import os
from pathlib import Path
import sys

import numpy as np


def prepare(dest):
    sys.path.insert(0, str(Path(__file__).resolve().parent.with_name("2026-11-28-remaining-p16")))
    from attribution import context
    study, mesh, ground, case, _ = context(1024)
    op = study.prior.operators(mesh, ground, case, "cut")
    P = np.stack([op.reduce(e) for e in np.eye(len(op.k))], axis=1)
    lift = np.zeros_like(mesh["nodes"], dtype=float)
    stages = {r["name"]:r["target_factor"] for r in case["stages"]}
    ramp = stages["reload"]-stages["reverse"]
    for bc in case["boundary"]["constraints"]:
        nodes = mesh["node_sets"][bc["node_set"]]
        normal = np.asarray(bc["direction"])
        assert np.count_nonzero(normal) == 1 and not any(bc["gradient"])
        lift[nodes] += ramp*bc["value_m"]*normal
    assert ramp == 0.2 and not op.boundary.any() and not (P@lift.ravel()).any()
    np.savez(dest, P=P, K=op.k, C=op.system.c, w=op.system.weight, lift=lift.ravel(),
             kn=op.system.kn, kt=op.system.kt, mu=op.system.mu, normals=op.system.normal)


def predict():
    with np.load(os.environ["P21_OPERATORS"]) as data:
        P,K,C,w,lift,kn,kt,mu,n=(data[k] for k in ("P","K","C","w","lift","kn","kt","mu","normals"))
    inputs=json.load(sys.stdin)
    status,native,q=zip(*inputs,strict=True)
    np.testing.assert_allclose(native,n,rtol=0,atol=1e-14)
    status=np.array(status)
    qn=np.einsum("ij,ij->i",q,n)
    shear=q-qn[:,None]*n
    tau=np.linalg.norm(shear,axis=1)
    u=shear/np.where(tau>0,tau,1)[:,None]
    nn=n[:,:,None]*n[:,None,:]
    pt=np.eye(3)-nn
    stick=kn[:,None,None]*nn+kt[:,None,None]*pt
    slide=stick-kt[:,None,None]*u[:,:,None]*u[:,None,:]-(mu*kn)[:,None,None]*u[:,:,None]*n[:,None,:]
    # At a yield surface the outgoing rate determines loading vs unloading.
    # Use the committed status as the initial branch, including open contacts.
    yielding=(status=="slip") | ((status=="stick") & (tau>0) & (abs(tau+mu*qn)<=32*np.finfo(float).eps*np.maximum(tau,1.)))
    active=status=="slip"
    for _ in range(33):
        D=np.where(active[:,None,None],slide,stick)
        D[status=="open"]=0
        T=K+np.einsum("qai,qab,qbj,q->ij",C,D,C,w,optimize=True)
        load=P@(T@lift)
        du=lift-P.T@np.linalg.solve(P@T@P.T,load)
        jump=C@du
        outward=kt*(u*jump).sum(1)+mu*kn*(n*jump).sum(1)
        new=yielding & (outward>0)
        if np.array_equal(new,active):
            break
        active=new
    else:
        raise ValueError("parent directional active set failed to stabilize")
    rel=float(np.linalg.norm(P@(T@du))/np.linalg.norm(load))
    assert rel < 1e-12
    print(json.dumps((jump.tolist(),du.tolist(),rel),allow_nan=False))


if __name__=="__main__":
    if sys.argv[1]=="prepare":
        prepare(Path(sys.argv[2]))
    else:
        predict()
