"""Produce or independently replay one sealed increment in the r500 branch."""

import argparse
import gzip
import json
import math
import os
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path

import numpy as np
from bridge_build import BINARY, ORIGIN, check
from compare import canonical, load, require
from experiment import HERE, ROOT, replay
from force_session import digest, point
from late_linear import DIM, NNZ, read_system
from step_directions import LAYOUT

FIRST = HERE / "native-whole"
H = 1 / 4096
SEED = "2b2a9798b4f90a4aa2eaa7d201cca063ee74787efb1094109d404bd89b4278ce"


def checked(raw):
    a = np.frombuffer(raw, "<f8")
    require(a.shape == (DIM,) and np.isfinite(a).all(), "wrong coordinate array")
    return a


def initial(index):
    raw = gzip.decompress((FIRST / "root-3.bin.gz").read_bytes())
    require(digest(raw) == SEED, "different displacement")
    array = np.frombuffer(point(), "<f8", 9963 * 3)
    return array[index] + checked(raw)


def parse(child):
    data = child.stdout.readline()
    require(data and data.endswith(b"\n"), "interrupted solver")
    return json.loads(data)


def ready(child, index, log):
    while True:
        row = parse(child)
        log(row)
        if row["kind"] == "ready":
            break
        require(
            row["kind"] in ("origin", "previous", "attempt_started"),
            "unexpected startup",
        )
    require(row["gravity"] == row["from"] + H == index * H, "wrong target")
    raw = child.stdout.read(8 * DIM)
    nodes = np.frombuffer(raw, "<u8").astype(int)
    require(
        len(set(nodes)) == DIM and nodes.max() < 3 * 9963 and nodes.min() >= 0,
        "wrong component map",
    )
    coords = canonical([[int(i // 3), int(i % 3), 1.0] for i in nodes])
    require(digest(coords) == LAYOUT, "different free component map")
    old = checked(child.stdout.read(8 * DIM))
    secant = checked(child.stdout.read(8 * DIM))
    log(
        {
            "kind": "coordinates",
            "map": digest(raw),
            "json": digest(coords),
            "old": digest(old.tobytes()),
            "secant": digest(secant.tobytes()),
        }
    )
    return nodes, old, secant, row


class Worker:
    def __init__(self, child, output, lab, index, log):
        self.child = child
        self.log = log
        self.output = output
        self.lab = lab
        self.count = 0
        self.nodes, self.old, self.secant, self.state = ready(child, index, log)
        self.gravity = index * H

    def send(self, raw, mode):
        require(
            self.count < 512
            and not any((p / "stop").exists() for p in (self.output, self.lab)),
            "stopped",
        )
        require(np.linalg.norm(checked(raw) - self.old) <= 0.01, "excessive change")
        self.child.stdin.write(bytes((mode,)) + raw)
        self.child.stdin.flush()
        event = parse(self.child)
        require(
            event["id"] == self.count
            and 1 <= event["required_max"] <= 50000
            and 129600 <= event["used"] <= 129600 * event["required_max"],
            "bad evaluation",
        )
        self.count += 1
        return event

    def sample(self, x, g, mode):
        require(g == self.gravity, "wrong load")
        return self.evaluate((self.old + x).astype("<f8").tobytes(), mode)

    def evaluate(self, raw, mode):
        require(mode in (3, 4), "expected a diagnostic evaluation")
        row = self.send(raw, mode)
        require(
            row["kind"] == "response"
            and row["gravity"] == self.gravity
            and row["mode"] == mode
            and row["scale_kn"] == self.state["scale_kn"],
            "different evaluation",
        )
        data = self.child.stdout.read(8 * (DIM if mode == 3 else 2 * DIM + 1 + 2 * NNZ))
        a, b = read_system(data) if mode == 4 else (None, checked(data))
        require(
            math.isclose(
                np.linalg.norm(b) / row["scale_kn"], row["force"], rel_tol=1e-12
            ),
            "wrong norm",
        )
        self.log(row | {"step": digest(raw), "data": digest(data)})
        return row, a, b

    def finish(self, absolute):
        raw = absolute.astype("<f8").tobytes()
        with (self.output / "absolute.bin").open("xb") as f:
            f.write(raw)
        pred = self.send(raw, 5)
        require(
            pred["kind"] == "predictor" and 0 <= pred["force"] <= 1e-8,
            "ineligible candidate",
        )
        self.log(pred | {"step": digest(raw)})
        self.child.stdin.close()
        results = [json.loads(r) for r in self.child.stdout]
        for event in results:
            self.log(event)
        require(self.child.wait() == 0 and len(results) == 3, "no sealed state")
        return pred, results


def confirm(ready_row, pred, results, index, build):
    notice, accepted, seal = results
    step = seal["attempt"]
    require(
        notice["kind"] == "newton"
        and notice["newton_iteration"] == 0
        and notice["maximum_material_partitions"] == pred["required_max"]
        and notice["relative_force_residual"]
        == pred["force"]
        == step["relative_force_residual"]
        <= 1e-8
        and accepted["kind"] == "accepted"
        and step["accepted"] is True
        and step["newton_iterations"] == 0
        and step["linear_solves"] == []
        and notice["progress"]
        == accepted["progress"]
        == step["progress_to"]
        == seal["gravity"]
        == index * H
        and step["progress_from"]
        == seal["from"]
        == ready_row["from"]
        == (index - 1) * H
        and seal["next"] == H
        and 0 <= seal["strain"] <= 0.05
        and seal["load"] == ready_row["load"]
        and seal["release"] == ready_row["release"]
        and seal["prefix"] == ready_row["ledger"]
        and seal["displacement"] == pred["displacement"]
        and seal["identity"]["solver_binary_sha256"] == build["binary"]
        and seal["accepted"] == 94 + index - 4068
        and seal["complete"] == (index == 4096),
        "invalid acceptance",
    )
    if index == 4069:
        prior = load(FIRST / "summary.json")
        require(
            ready_row["parent"] == prior["parent"]
            and seal["strain"] == prior["native_trial"]["strain"]
            and pred["force"] == prior["native_trial"]["force"],
            "changed first trial",
        )
    return seal


def verified(lab, cp, record):
    require(cp.is_file() and replay.sha(cp) == record["file"], "wrong checkpoint bytes")
    reply = json.loads(
        subprocess.check_output([lab / BINARY, lab, "verify", cp], cwd=lab)
    )
    require(reply == record | {"kind": "verified"}, "checkpoint restore mismatch")
    return reply


class Probe(Worker):
    def send(self, raw, mode):
        require(mode in (3, 4), "diagnostic mode cannot submit a predictor")
        return super().send(raw, mode)

    def finish(self, absolute):
        raise ValueError("diagnostic mode cannot commit a solution")


@contextmanager
def diagnostic(lab, root, index, log, stop_folder=None):
    """Read a verified restart and deliberately exit before a predictor is delivered."""
    parent = root / str(index - 1)
    record = load(parent / "receipt.json")["sealed"]
    cp = parent / "checkpoint.json"
    build = check(lab)
    require(
        build == load(lab / "build.json")
        and record["identity"]["solver_binary_sha256"] == build["binary"]
        and replay.sha(cp) == record["file"]
        and not (lab / "stop").exists(),
        "different diagnostic parent",
    )
    with tempfile.TemporaryDirectory(dir=root) as folder:
        with subprocess.Popen(
            [lab / BINARY, lab, "advance", cp],
            cwd=folder,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        ) as child:
            try:
                worker = Probe(child, stop_folder or Path(folder), lab, index, log)
                require(
                    worker.state["parent"] == record["state"]
                    and worker.state["ledger"] == record["ledger"],
                    "wrong restart",
                )
                yield worker
            finally:
                if child.poll() is None:
                    child.stdin.write(bytes([0]))
                child.stdin.close()
                extra = child.stdout.read()
                error = child.stderr.read()
                child.wait()
        require(
            not extra
            and child.returncode != 0
            and error.strip() == b'Error: Control("branch stopped before trial")'
            and not list(Path(folder).iterdir()),
            "unexpected trial or checkpoint",
        )


def run(lab, output, index, previous=None, repeat=None, solver=None):
    build = check(lab)
    require(
        build == load(lab / "build.json")
        and 4069 <= index <= 4096
        and (index == 4069) == (previous is None)
        and (previous is None or previous.is_dir())
        and output.is_relative_to((ROOT / "runs").resolve())
        and not output.exists()
        and all(
            p is None or not output.is_relative_to(p) for p in (lab, previous, repeat)
        )
        and not (lab / "stop").exists(),
        "wrong destination, step or solver",
    )
    args = [lab / BINARY, lab, "replay" if repeat else "advance"]
    env = os.environ.copy()
    prev = None
    if previous:
        prev = load(previous / "receipt.json")["sealed"]
        cp = previous / "checkpoint.json"
        require(
            prev["gravity"] == (index - 1) * H and replay.sha(cp) == prev["file"],
            "wrong parent",
        )
        args.append(cp)
    checkpoint = (repeat or output) / "checkpoint.json"
    if repeat:
        env["SC_EXPECTED"] = str(checkpoint)
    output.mkdir()
    with (output / "trace.jsonl").open("xb") as stream:

        def log(item):
            stream.write(canonical(item) + b"\n")
            stream.flush()

        with subprocess.Popen(
            args, cwd=output, env=env, stdin=subprocess.PIPE, stdout=subprocess.PIPE
        ) as child:
            try:
                worker = Worker(child, output, lab, index, log)
                if prev:
                    require(
                        worker.state["parent"] == prev["state"]
                        and worker.state["ledger"] == prev["ledger"],
                        "changed restart",
                    )
                if repeat:
                    raw = (repeat / "absolute.bin").read_bytes()
                    require(
                        digest(raw) == load(repeat / "receipt.json")["predictor"],
                        "changed seed",
                    )
                    absolute = checked(raw)
                elif index == 4069:
                    absolute = initial(worker.nodes)
                else:
                    require(solver is not None, "missing predictor")
                    absolute = solver(worker)
                pred, results = worker.finish(absolute)
                sealed = confirm(worker.state, pred, results, index, build)
            finally:
                if not child.stdin.closed:
                    if child.poll() is None:
                        child.stdin.write(b"\0")
                    child.stdin.close()
                child.stdout.read()
                child.wait()
        require(
            sealed["kind"] == ("replayed" if repeat else "sealed"), "wrong exit mode"
        )
        if prev:
            require(
                sealed["holding"] == prev["holding"]
                and (
                    index == 4096
                    or sealed["previous_displacement"] == prev["displacement"]
                ),
                "lost secant",
            )
        if repeat:
            require(
                sealed
                == load(repeat / "receipt.json")["sealed"] | {"kind": "replayed"},
                "different replay",
            )
        else:
            log(verified(lab, checkpoint, sealed))
    require(check(lab) == build, "changed solver")
    data = {
        "origin": ORIGIN,
        "index": index,
        "solver": build["binary"],
        "parent": worker.state["parent"],
        "previous": prev["file"] if prev else None,
        "predictor": digest(absolute.tobytes()),
        "log": replay.sha(output / "trace.jsonl"),
        "sealed": sealed,
    }
    with (output / "receipt.json").open("xb") as stream:
        stream.write(canonical(data) + b"\n")
    print(
        index,
        sealed["kind"],
        sealed["attempt"]["relative_force_residual"],
        sealed["strain"],
        sealed["file"],
        flush=True,
    )
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("lab", type=lambda s: Path(s).resolve())
    cli.add_argument("output", type=lambda s: Path(s).resolve())
    cli.add_argument("index", type=int)
    cli.add_argument("--previous", type=lambda s: Path(s).resolve())
    cli.add_argument("--repeat", type=lambda s: Path(s).resolve())
    run(**vars(cli.parse_args()))
