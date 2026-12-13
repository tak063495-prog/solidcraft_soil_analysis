"""Replay prescribed near-parent displacements with actual target loads and substeps."""

import json
import math
import struct
import subprocess
from contextlib import contextmanager

import ijson
import numpy as np
from compare import load, require
from force_gravity import PARENT, TARGET
from force_lab import PROJECTION
from force_native import MODE, check
from force_session import digest, point
from late_linear import DIM, NNZ, read_system
from retain import BINARY


def decode(data, raw, request, gravity, idx):
    require(
        data["kind"] == "response"
        and data["mode"] == request
        and data["gravity"] == gravity
        and data["id"] == idx
        and data["scale_kn"] > 1
        and 129600 <= data["required"] <= 135855
        and 1 <= data["required_max"] <= 8
        and data["used"] == (135855 if request <= 2 else data["required"]),
        "bad material evaluation",
    )
    if request in (2, 4):
        a, b = read_system(raw)
    else:
        require(len(raw) == 8 * DIM, "truncated force")
        a, b = None, np.frombuffer(raw, "<f8")
    require(
        np.isfinite(b).all()
        and math.isclose(
            np.linalg.norm(b) / data["scale_kn"], data["force"], rel_tol=1e-12
        )
        and data["trial_zero"]
        == (data["force"] if request == 5 and data["force"] <= 1e-8 else None),
        "bad force or predictor trial",
    )
    return a, b


class Worker:
    def __init__(self, child, path, log, *, whole=False):
        self.child = child
        self.path = path
        self.log = log
        self.count = 0
        self.whole = whole

    def sample(self, x, gravity, mode):
        require(
            self.count < 512
            and x.shape == (DIM,)
            and np.linalg.norm(x) <= 0.01
            and PARENT <= gravity <= TARGET
            and mode in (1, 2, 3, 4, 5)
            and (
                mode != 5
                or (gravity == TARGET if self.whole else PARENT < gravity < TARGET)
            ),
            "invalid query",
        )
        require(not (self.path / "stop").exists(), "native stop")
        buf = x.astype("<f8").tobytes()
        self.child.stdin.write(struct.pack("<Bd", mode, gravity) + buf)
        self.child.stdin.flush()
        event = json.loads(self.child.stdout.readline())
        if event["kind"] == "newton":
            require(
                mode == 5
                and event["progress"] == gravity
                and event["newton_iteration"] == 0
                and event["relative_force_residual"] <= 1e-8,
                "unexpected native iteration",
            )
            self.log(event)
            observed = event["relative_force_residual"]
            event = json.loads(self.child.stdout.readline())
        else:
            observed = None
        length = 8 * (2 * DIM + 1 + 2 * NNZ if mode in (2, 4) else DIM)
        raw = self.child.stdout.read(length)
        a, b = decode(event, raw, mode, gravity, self.count)
        require(observed == event["trial_zero"], "missing trial notification")
        if not self.count:
            require(
                digest(raw) == load(PROJECTION / "summary.json")["system"],
                "different initial matrix",
            )
        self.log(event | {"step": digest(buf), "data": digest(raw)})
        self.count += 1
        return event, a, b


@contextmanager
def session(folder, log, *, verify=check, mode=MODE):
    build = verify(folder)
    require(
        build == load(folder / "build.json") and not (folder / "stop").exists(),
        "bad build or stopped",
    )
    with (folder / "incomplete.json").open("rb") as f:
        holding = np.array(
            next(ijson.items(f, "geostatic.initial_holding_load_kn", use_float=True)),
            dtype="<f8",
        )
    require(
        holding.shape == (3 * 9963,) and np.isfinite(holding).all(),
        "invalid holding load",
    )
    reference = load(PROJECTION / "summary.json")
    with subprocess.Popen(
        [folder / BINARY, folder, mode],
        cwd=folder,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
    ) as child:
        try:
            child.stdin.write(point() + holding.tobytes())
            child.stdin.flush()
            source = json.loads(child.stdout.readline())
            attempt = json.loads(child.stdout.readline())
            require(
                source["kind"] == "source"
                and source["parent"] == reference["parent"]
                and source["binary"] == build["binary"]
                and source["input"] == reference["input"]
                and source["mode"] == mode
                and attempt["kind"] == "attempt_started"
                and attempt["progress"] == TARGET,
                "wrong state",
            )
            log(source)
            log(attempt)
            worker = Worker(child, folder, log, whole=mode == "force_whole")
            row, _, _ = worker.sample(np.zeros(DIM), TARGET, 2)
            require(
                row["force"] == reference["initial"]["force"], "changed reference force"
            )
            yield worker
            child.stdin.write(b"\0")
            child.stdin.close()
            records = [json.loads(line) for line in child.stdout]
            require(child.wait() == 0 and len(records) == 2, "unexpected exit")
            rejected, end = records
            require(
                rejected["kind"] == "rejected"
                and rejected["progress"] == TARGET
                and end["kind"] == "outcome"
                and end["accepted"] is False
                and end["progress"] == PARENT
                and end["state"] == reference["parent"]
                and end["reason"]
                == rejected["reason"]
                == "numerical solve failed: native diagnostics complete",
                "changed final state",
            )
            for item in records:
                log(item)
        finally:
            if child.poll() is None:
                if not child.stdin.closed:
                    child.stdin.close()
                child.stdout.read()
                child.wait()
    require(verify(folder) == build, "evaluator changed")
