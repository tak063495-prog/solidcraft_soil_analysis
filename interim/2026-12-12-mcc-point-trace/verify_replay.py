"""Try corruptions against the actual release trace, and exercise file safety."""

import argparse
import copy
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

from replay import verify


class TraceChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.events = []
        with (work / "point-trace.jsonl").open(encoding="utf-8") as f:
            for line in f:
                event = json.loads(line)
                cls.events.append(event)
                if event["event"] == "end" and event["error"]:
                    break
        assert cls.events[-1]["index"] == 4
        assert cls.events[-1]["event"] == "end"

    def reject(self, topic, key, replacement, last=False):
        rows = copy.deepcopy(self.events)
        row = next(x for x in (reversed(rows) if last else rows) if x["event"] == topic)
        row[key] = replacement(row[key])

        # Force a separate failure if the mutated prefix was consumed silently.
        def stream():
            yield from rows
            raise RuntimeError("corruption not detected")

        with self.assertRaises(AssertionError):
            verify(iter(stream()))

    def test_bad_input_digest(self):
        self.reject("begin", "sha256", lambda _: "0" * 64)

    def test_wrong_point(self):
        self.reject("begin", "point", lambda p: p + 1)

    def test_wrong_substep_state(self):
        self.reject("substep", "state", lambda s: dict(s, void_ratio=0.0))

    def test_wrong_candidate(self):
        self.reject("candidate", "x", lambda x: x[:-1] + [1.0])

    def test_accepted_negative_multiplier(self):
        self.reject("candidate", "accepted", lambda _: True, last=True)

    def test_missing_last_rejection(self):
        rows = self.events[:-2] + self.events[-1:]
        with self.assertRaises(AssertionError):
            verify(iter(rows))

    def test_existing_output_is_not_replaced(self):
        with TemporaryDirectory() as d:
            f = Path(d) / "out.jsonl"
            f.write_bytes(b"existing evidence")
            result = subprocess.run(
                [exe, work / "point-input.jsonl", f], capture_output=True
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(f.read_bytes(), b"existing evidence")

    def test_malformed_request_has_no_completion_marker(self):
        with TemporaryDirectory() as d:
            input_file = Path(d) / "bad.jsonl"
            output = Path(d) / "out.jsonl"
            with (work / "point-input.jsonl").open("rb") as f:
                input_file.write_bytes(f.readline() + b"{}\n")
            result = subprocess.run([exe, input_file, output], capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            rows = [json.loads(line) for line in output.read_bytes().splitlines()]
            self.assertEqual(rows[-1]["event"], "end")
            self.assertFalse(any(row["event"] == "complete" for row in rows))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("requires Python without -O")
    parser = argparse.ArgumentParser()
    parser.add_argument("exe", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    exe, work = args.exe.resolve(), args.work
    unittest.main(argv=[__file__])
