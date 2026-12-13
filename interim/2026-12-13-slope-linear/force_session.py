"""One isolated, read-only Rust process per predictor experiment."""

import gzip
import hashlib
import json
import math
import subprocess
from contextlib import contextmanager

import force_lab
import numpy as np
from compare import load, require
from force_audit import check_point
from force_lab import MODE, PROJECTION
from late_linear import DIM, NNZ, read_system
from retain import BINARY


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def point():
    data = gzip.decompress((PROJECTION / "point.bin.gz").read_bytes())
    check_point(data, 8, 135855)
    require(
        digest(data) == load(PROJECTION / "summary.json")["point_sha256"],
        "different point",
    )
    return data


def decode(event, raw, expected, tangent, scale):
    require(
        event["kind"] == "response"
        and event["id"] == expected
        and event["tangent"] is tangent
        and event["scale_kn"] == scale
        and type(event["shortage"]) is int
        and 0 <= event["shortage"] <= 129600,
        "wrong response",
    )
    if event["shortage"]:
        require(event["force"] is None and not raw, "evaluated uncovered candidate")
        return None, None
    if tangent:
        matrix, force = read_system(raw)
    else:
        require(len(raw) == 8 * DIM, "truncated residual")
        matrix, force = None, np.frombuffer(raw, "<f8")
    require(
        np.isfinite(force).all()
        and math.isclose(np.linalg.norm(force) / scale, event["force"], rel_tol=1e-12),
        "inconsistent response norm",
    )
    return matrix, force


class Session:
    def __init__(self, child, folder, log):
        self.child = child
        self.folder = folder
        self.count = 0
        self.log = log
        self.ref = load(PROJECTION / "summary.json")

    def sample(self, step, tangent=False):
        require(
            self.count < 512 and step.shape == (DIM,) and np.linalg.norm(step) <= 0.01,
            "displacement or sample budget",
        )
        if not self.count:
            require(tangent and np.all(step == 0), "first query must match reference")
        require(not (self.folder / "stop").exists(), "diagnostic stop")
        raw = step.astype("<f8").tobytes()
        self.child.stdin.write(bytes([2 if tangent else 1]) + raw)
        self.child.stdin.flush()
        event = json.loads(self.child.stdout.readline())
        length = 8 * (2 * DIM + 1 + 2 * NNZ if tangent else DIM)
        reply = b"" if event.get("shortage") else self.child.stdout.read(length)
        a, b = decode(
            event, reply, self.count, tangent, self.ref["initial"]["scale_kn"]
        )
        if not self.count:
            require(
                digest(reply) == self.ref["system"], "initial matrix and load mismatch"
            )
        self.log(event | {"step": digest(raw), "data": digest(reply)})
        self.count += 1
        return event, a, b


@contextmanager
def open_session(folder, log):
    build = force_lab.check(folder)
    require(
        load(folder / "build.json") == build and not (folder / "stop").exists(),
        "changed build or stopped",
    )
    ref = load(PROJECTION / "summary.json")
    with subprocess.Popen(
        [folder / BINARY, folder, MODE],
        cwd=folder,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
    ) as process:
        try:
            process.stdin.write(point())
            process.stdin.flush()
            source = json.loads(process.stdout.readline())
            attempt = json.loads(process.stdout.readline())
            require(
                source["kind"] == "source"
                and source["mode"] == MODE
                and source["input"] == ref["input"]
                and source["parent"] == ref["parent"]
                and source["binary"] == build["binary"]
                and attempt["kind"] == "attempt_started"
                and attempt["progress"] == ref["target"],
                "wrong parent",
            )
            log(source)
            log(attempt)
            yield Session(process, folder, log)
            process.stdin.write(b"\0")
            process.stdin.close()
            records = [json.loads(line) for line in process.stdout]
            require(process.wait() == 0 and len(records) == 2, "unexpected worker exit")
            rejected, end = records
            require(
                rejected["kind"] == "rejected"
                and rejected["progress"] == ref["target"]
                and end["kind"] == "outcome"
                and end["accepted"] is False
                and end["state"] == ref["parent"]
                and end["progress"] == ref["start"]
                and end["reason"]
                == rejected["reason"]
                == "numerical solve failed: predictor diagnostics complete",
                "unverified exit",
            )
            for entry in records:
                log(entry)
        finally:
            if process.poll() is None:
                # Worker has no writable simulation state. Signal EOF and drain
                # any partial response if a validation rejected the stream.
                if not process.stdin.closed:
                    process.stdin.close()
                process.stdout.read()
                process.wait()
    require(force_lab.check(folder) == build, "changed evaluator")
