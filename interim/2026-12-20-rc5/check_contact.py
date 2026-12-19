"""Recheck the extracted 2.5 contact evidence without the large 2.1 archive."""

import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent.parent), str(HERE.parent / "2026-12-16-accuracy")]
from join_endpoint import db, join, records, verified
from patch_dump import PINS

from scripts import trial_corrections as tc

# The earlier contact-trace directory also has a slip_report module.
sys.path.insert(0, str(HERE.parent / "2026-12-16-accuracy"))
from slip_report import gather


def check(folder):
    last = 874
    if tc.audit(db.FIXED_874_HASH, end=last) != 20400:
        raise ValueError("incomplete corrections")
    data = gzip.decompress(tc.WITNESS.read_bytes())
    if hashlib.sha256(data).hexdigest() != tc.DIGEST:
        raise ValueError("changed displacement witness")
    fields = np.frombuffer(data, dtype="<f8", offset=750).reshape(2, 2, -1, 750)
    path, _, _, _, _ = records(last + 1)
    incoming = verified(json.loads(path.read_bytes()), last + 1)
    with TemporaryDirectory() as d:
        surfaces = Path(d)
        for i, side in enumerate(("plus", "minus")):
            np.savez(surfaces / f"surface-{side}.npz", u=fields[i, 1])
            for level in (9, 14):
                patch = folder / f"ep{last}{side}.depth-{level}.json"
                if (
                    hashlib.sha256(patch.read_bytes()).hexdigest()
                    != PINS[last, side, level]
                ):
                    raise ValueError("different moments")
            feedback = json.loads((folder / f"fb{last + 1}{side}.json").read_bytes())
            if feedback != incoming[side]["feedback"]:
                raise ValueError("different feedback")
        proof = join(folder, surfaces, last)
        if (
            proof != json.loads(db.FIXED_874.read_bytes())
            or db.digest(db.FIXED_874) != db.FIXED_874_HASH
        ):
            raise ValueError("different contact endpoint")
    slip = gather(folder / "cert874", last, report_failures=True)
    if slip != json.loads((HERE / "slip.json").read_bytes()):
        raise ValueError("different slip bounds")
    print("Verified 20400 corrections, endpoint 874, slip bounds and incoming 875")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    check(cli.parse_args().folder)
