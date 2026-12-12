"""Check the ambiguity guard and changed files using a real split JOINT job."""

import argparse
import shutil
import sys
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from stage_profile import generate, review


@contextmanager
def fail(message):
    try:
        yield
    except ValueError as e:
        if message not in str(e):
            raise
        print("rejected", message)
        return
    raise RuntimeError(f"expected error {message}")


def verify(job, target):
    with TemporaryDirectory(dir=target) as temp:
        storage = Path(temp)
        local = storage / "copied review"
        shutil.copytree(job, local)
        output = storage / "line"
        settings = {
            "start": [0, 0.35, 0.5],
            "end": [1, 0.35, 0.5],
            "segments": 40,
            "region": None,
        }
        with fail("ambiguous station"):
            generate(local, output, settings)
        if output.exists():
            raise RuntimeError("left ambiguous result")
        settings["region"] = 2
        generate(local, output, settings)
        with fail("new output directory"):
            generate(local, output, settings)
        for name in ["profile.csv", "index.html"]:
            p = output / name
            old = p.read_bytes()
            p.write_bytes(old + b" ")
            with fail("profile changed"):
                generate(local, output)
            p.write_bytes(old)
        p = output / "profile.json"
        old = p.read_bytes()
        p.write_bytes(old.replace(b'"region": 2', b'"region": 1'))
        with fail("manifest changed"):
            generate(local, output)
        p.write_bytes(old)
        for name, error in [
            (review.RESULT, "changed input or result"),
            (review.SECTION, "review file inventory changed"),
        ]:
            p = local / name
            old = p.read_bytes()
            p.write_bytes(old + b" ")
            with fail(error):
                generate(local, output)
            p.write_bytes(old)
        print("restored", generate(local, output))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    parser.add_argument("temp", type=Path)
    a = parser.parse_args()
    verify(a.job, a.temp)
