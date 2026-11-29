"""Repeat one authorized C-01 trajectory; observe the native accepted half/end states."""
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

HERE=Path(__file__).resolve().parent
P20=HERE.with_name("2026-11-28-remaining-p20")
P7=HERE.with_name("2026-11-26-remaining-p7")
P14=HERE.with_name("2026-11-27-remaining-p14")
P15=HERE.with_name("2026-11-28-remaining-p15")


def run(work,route,n):
    name=f"{route}-{n}"
    folder=work/name
    folder.mkdir()
    env={k:v for k,v in os.environ.items() if not re.match(r"P\d+_",k)}
    env.update(P7_SWITCH_HALF="1",P21_SAMPLE=str(folder/"samples.jsonl"))
    args=[]
    if route=="original":
        archive=P7/f"c01/original{n}"
        args=["--methods",archive/"options.json"]
        if n==1024:
            env.update(P10_LABELS="1",P14_GAP="1",P15_RELOAD="1",P16_SLIP="1",P17_WORK="1",
                       P18_OBSERVE="1",P18_CONTROL="1",P19_CONTROL="1",P20_SLIP_OBSERVE="1",
                       P11_CROSS=str(HERE.with_name("2026-11-27-remaining-p12")/"c01/reload/plan.json"),
                       P21_TANGENT=str(HERE/"tangent.py"),P21_OPERATORS=str(work/"operators.npz"),
                       P21_FORECAST=str(folder/"forecasts.jsonl"))
    else:
        archive=(P15 if route=="outer" else P14)/"c01/alternate"/route/str(n)
        env.update(P11_OBSERVE="1",P10_KNOTS=str(P14/"c01/alternate"/route/"plan.json"))
        if route=="outer":
            env["P15_OUTER"]="1"
    cmd=[work/"probe/target/release/examples/c01_methods","examples/joint-water-column-tet10-mesh.json",
         "examples/ground-joint-water-mc.json",archive/"input.json",folder/"result.json",*args]
    with (folder/"trace").open("xb") as trace:
        subprocess.run(cmd,env=env,stdout=subprocess.DEVNULL,stderr=trace,timeout=86400,check=True)
    result=json.loads((folder/"result.json").read_text())
    reference=P20/"c01/original" if route=="original" and n==1024 else archive
    assert result["complete"] and result["stages"]==json.loads((reference/"result.json").read_text())["stages"]
    with (folder/"trace").open("rb") as a,gzip.open(reference/"trace.jsonl.gz","rb") as b:
        sha,prior=[hashlib.file_digest(f,"sha256").hexdigest() for f in (a,b)]
    if sha!=prior:
        # Different environments can affect roundoff. Compare the actual decisions separately.
        def verdicts(lines):
            return [(r["stage"],r["from"],r["to"],r["accepted"]) for line in lines
                    if line.startswith("{") and "accepted" in (r:=json.loads(line))]
        with (folder/"trace").open() as a,gzip.open(reference/"trace.jsonl.gz","rt") as b:
            assert verdicts(a)==verdicts(b)
    (folder/"audit.json").write_text(json.dumps(dict(trace_sha256=sha,prior_trace_sha256=prior,
        stages=result["stages"],matching_verdicts=True),indent=2)+"\n")


if __name__=="__main__":
    run(Path(sys.argv[1]).resolve(),sys.argv[2],int(sys.argv[3]))
