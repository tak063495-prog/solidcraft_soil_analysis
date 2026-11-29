"""Propagate the certified prefix with the measured leaf cohort, including the next test."""
from destination import OUT
import csv
import gzip
import json
from pathlib import Path
import sys
import shutil

import numpy as np

from face_data import HERE, P21, proof, save
from minus_support import paired


def run(work):
    work.mkdir(parents=True,exist_ok=True)
    with gzip.open(OUT/"c02/minus-833-leaves.csv.gz","rt") as f:
        chosen = {(int(r["block"]),int(r["leaf"])) for r in csv.DictReader(f) if r["selected"]=="True"}
    inherited = proof.base_run
    def run_chain(sign,out,mode):
        default_paired = proof.p16.paired
        def observer(*args):
            if args[-1].stem=="minus-833-pair":
                return paired(*args,chosen)[1]
            return default_paired(*args)
        proof.p16.paired = observer
        inherited(sign,out,mode)
    proof.base_run = run_chain
    proof.p16.run = lambda s,o,m:proof.install_and_run(s,o,m,True,True,False,False)
    proof.p20.run("minus",work)
    result = json.loads((work/"minus.json").read_text())
    prior = json.loads((P21/"c02/both/minus.json").read_text())
    assert result["steps"][:3]==prior["steps"][:3]
    row, = [r for r in result["steps"] if r["step"]==833]
    assert row["included"] and row["previous_radius_m"]==prior["steps"][-1]["previous_radius_m"]
    diagnostic = json.loads((OUT/"c02/minus-833.json").read_text())
    np.testing.assert_allclose(row["inverse_test"]["ball_image_upper_m"]*1e9,
                               diagnostic["after"]["image_nm"],rtol=1e-13)
    save("minus-recertification.json",result)
    for step, kinds in [(833,("history","pair")), (result["steps"][-1]["step"],("direct","history","pair"))]:
        for kind in kinds:
            file = work/f"minus-{step}-{kind}.npz"
            if file.exists():
                shutil.copyfile(file,OUT/"c02"/("recert-"+file.name))


if __name__ == "__main__":
    run(Path(sys.argv[1]))
