"""Keep the first observed periodic slope section past each requested load."""

import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import inspect_stage_progress as progress
import slope_section as section

require = section.require


def check_trace(run, rec, snap):
    """Bind the material state to decisions, not the latest trial's target."""
    saved = snap["recovery"]
    require(
        rec["generation"] == saved["generation"]
        and rec["checkpoint_sha256"] == saved["digest"]
        and run["geostatic"]["progress"] == saved["progress"],
        "unexpected saved progress",
    )
    attempts = run["geostatic"]["attempts"]
    require(len(attempts) <= len(snap["trials"]), "missing published trials")
    for trial, event in zip(attempts, snap["trials"][: len(attempts)], strict=True):
        ok = trial["accepted"]
        require(
            event["stageIndex"] == 0
            and event["stage"] == trial["stage"]
            and event["tag"] != "open"
            and (event["tag"] == "ok") == ok
            and event["start"] == trial["progress_from"]
            and event["target"] == trial["progress_to"]
            and event["reason"] == trial["reason"],
            "checkpoint and published decisions differ",
        )
        if ok:
            require(
                event["iteration"] == trial["newton_iterations"]
                and event["iteration"] <= snap["limits"]["maxNewton"]
                and event["force"] == trial["relative_force_residual"]
                and event["force"] <= snap["limits"]["geostatic"]
                and event["linearIterations"]
                == sum(s["iterations"] for s in trial["linear_solves"]),
                "accepted solver history differs",
            )
    require(
        sum(t["accepted"] for t in attempts) == saved["accepted"],
        "wrong accepted count",
    )


class Recorder:
    def __init__(self, job, output, targets, *, keep=False, resume=False, verify=False):
        require(not (verify and resume), "choose verification or recording")
        self.read_only = verify
        self.folder = job.resolve()
        require(
            not output.is_symlink()
            and not output.resolve().is_relative_to(self.folder),
            "use a directory outside the source job",
        )
        require(
            0 < len(targets) <= 20
            and list(targets) == sorted(set(targets))
            and all(0 < p < 100 for p in targets),
            "specify 1..20 strictly increasing percentages between 0 and 100",
        )
        self.pending = list(targets)
        self.sections = section.Sections(self.folder / "inputs/mesh.json")
        self.raw = (self.folder / "job.json").read_bytes()
        self.job = section.verified_job(self.raw, self.sections.mesh_digest)
        self.keep = keep or resume
        self.pointer = self.page = self.report = None
        self.generation = 0
        self.matched = []
        if not (resume or verify):
            output.mkdir()
        self.output = output.resolve()
        if resume:
            require(
                not (self.output / "stop").exists(), "stop request is still present"
            )
        if resume or verify:
            self.restore()

    def restore(self):
        """Replay retained generations. Never trust the viewer as material history."""
        require(self.output.is_dir(), "missing output directory")
        snap = progress.snapshot(self.folder)
        require(snap["job"] == self.job["job_id"], "different monitored job")
        accepted = [t for t in snap["trials"] if t["tag"] == "ok"]
        archives = list(self.output.glob("generation-*"))
        require(
            0 < len(archives) <= len(self.pending)
            and not any(self.output.glob(".writing-*")),
            "expected complete archives made with --keep",
        )
        for path in sorted(
            archives, key=lambda p: int(p.name.removeprefix("generation-"))
        ):
            generation = int(path.name.removeprefix("generation-"))
            require(
                path.is_dir()
                and not path.is_symlink()
                and path.resolve() == path
                and path.name == f"generation-{generation}"
                and not (path / "job.json").is_symlink()
                and (path / "job.json").read_bytes() == self.raw
                and not (path / "recovery.json").is_symlink(),
                "archive does not belong to the monitored job",
            )
            pointer = progress.pointer(path)
            saved = progress.recovery(
                path, pointer, snap["job"], snap["interval"], accepted, False
            )
            require(
                saved
                and self.generation < generation == saved["generation"]
                and snap["recovery"]
                and generation <= snap["recovery"]["generation"],
                "wrong archived generation",
            )
            rec, run = section.read_snapshot(path, self.job)
            check_trace(run, rec, {**snap, "recovery": saved})
            self.sections.add(self.job, rec, run)
            del run
            reached = self.reached(saved)
            require(reached, "archived generation missed its target")
            self.record(generation, reached)
            self.generation = generation
            self.pointer = pointer
        data = self.sections.data()
        self.report = self.report_bytes(data)
        self.page = section.render(data).encode()
        self.check_viewer()

    def reached(self, saved):
        return [p for p in self.pending if saved["progress"] >= p / 100]

    def record(self, gen, reached):
        summary = self.sections.frames[-1]["summary"]
        self.matched.append(
            {
                "generation": gen,
                "targets_percent": reached,
                "progress": summary["progress"],
            }
        )
        self.pending = self.pending[len(reached) :]

    def report_bytes(self, data):
        report = {
            **data["info"],
            "snapshots": [f["summary"] for f in data["frames"]],
            "milestones": self.matched,
            "pending_percent": self.pending,
        }
        return (json.dumps(report, allow_nan=False, indent=2) + "\n").encode()

    def check_viewer(self):
        # Check both files before publishing an archive or a replacement.
        # The writer rechecks each prior value immediately before replacing it.
        require(self.output.resolve() == self.output, "output directory changed")
        for name, previous in (
            ("index.html", self.page),
            ("snapshots.json", self.report),
        ):
            path = self.output / name
            require(
                not path.is_symlink()
                and (
                    not path.exists()
                    if previous is None
                    else path.is_file() and path.read_bytes() == previous
                ),
                "viewer was changed outside this process",
            )

    def capture(self, snap, pointer, reached):
        require(not self.read_only, "cannot record during verification")
        self.check_viewer()
        archive = {"job.json": self.raw} if self.keep else None
        try:
            rec, run = section.read_snapshot(self.folder, self.job, archive)
        except (OSError, ValueError):
            if progress.pointer(self.folder) != pointer:
                return False
            raise
        if progress.pointer(self.folder) != pointer:
            return False
        check_trace(run, rec, snap)
        self.sections.add(self.job, rec, run)
        del run
        data = self.sections.data()
        gen = rec["generation"]
        if archive:
            # Only complete directories become visible under a generation name.
            temp = self.output / f".writing-{gen}"
            temp.mkdir()
            for name, raw in archive.items():
                with (temp / name).open("xb") as writer:
                    writer.write(raw)
            dest = self.output / f"generation-{gen}"
            require(
                not dest.exists() and not dest.is_symlink(), "archive already exists"
            )
            temp.rename(dest)
        summary = data["frames"][-1]["summary"]
        self.record(gen, reached)
        self.report = progress.publish(
            self.output / "snapshots.json",
            self.report_bytes(data),
            self.report,
        )
        self.page = progress.publish(
            self.output / "index.html", section.render(data).encode(), self.page
        )
        print(
            f"Generation {gen} at {summary['progress']:.10g} covers {reached} percent",
            flush=True,
        )
        return True

    def poll(self):
        require(not self.read_only, "cannot record during verification")
        if not self.pending or (self.output / "stop").exists():
            return True
        _, status = progress.diag.job_header(self.folder)
        require(status["job_id"] == self.job["job_id"], "different monitored job")
        require(
            status["state"] in progress.TERMINAL | {"running", "prepared"},
            "unknown job state",
        )
        pointer = progress.pointer(self.folder)
        if pointer == self.pointer:
            return status["state"] in progress.TERMINAL
        require(pointer is not None, "lost periodic recovery")
        snap = progress.snapshot(self.folder)
        require(snap["job"] == self.job["job_id"], "different monitored job")
        if pointer != progress.pointer(self.folder):
            return False
        saved = snap["recovery"]
        require(
            saved and saved["generation"] > self.generation,
            "replaced or stale recovery",
        )
        if saved["stageIndex"] > 0 or saved["progress"] == 1:
            return True
        require(
            saved["stage"] == "geostatic_equilibration", "expected initial equilibrium"
        )
        reached = self.reached(saved)
        if reached and not self.capture(snap, pointer, reached):
            return False
        self.pointer = pointer
        self.generation = saved["generation"]
        return not self.pending or snap["state"] in progress.TERMINAL


def monitor(
    job, output, targets, *, keep=False, watch=None, resume=False, verify=False
):
    if verify:
        require(watch is None and not keep, "verification is read-only and runs once")
        replay = Recorder(job, output, targets, resume=resume, verify=True)
        print(
            f"Verified {len(replay.matched)} retained generations through generation {replay.generation}."
        )
        return
    require(
        watch is None or 5 <= watch <= 3600, "watch interval must be 5..3600 seconds"
    )
    recorder = Recorder(job, output, targets, keep=keep, resume=resume)
    while not recorder.poll() and watch:
        time.sleep(watch)
    if recorder.pending:
        print("Not captured (percent):", recorder.pending, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("percent", type=float, nargs="+")
    parser.add_argument(
        "--watch", type=int, help="poll interval in seconds, otherwise check once"
    )
    parser.add_argument(
        "--keep",
        action="store_true",
        help="also retain each verified source checkpoint",
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--resume",
        action="store_true",
        help="verify a stopped --keep recording and continue with the same targets",
    )
    mode.add_argument(
        "--verify",
        action="store_true",
        help="read-only replay of retained generations using the same targets",
    )
    args = parser.parse_args()
    monitor(
        args.job,
        args.output,
        args.percent,
        keep=args.keep,
        watch=args.watch,
        resume=args.resume,
        verify=args.verify,
    )
