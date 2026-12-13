"""Bind a completed first material process to its pre-send receipt."""

import json
import re

from entry import encode, require, sha


def record(receipt, result):
    require(type(result.returncode) is int, "missing child exit code")
    raw = receipt.read_bytes()
    prepared = json.loads(raw)
    message = {
        "schema": "nc01-material-response/1",
        "trial": prepared["trial"],
        "prepared_sha256": sha(raw),
        "batch_sha256": prepared["batch_sha256"],
        "returncode": result.returncode,
    }
    for key in ("stdout", "stderr"):
        stream = getattr(result, key)
        require(isinstance(stream, bytes), "expected a binary material response")
        message[key] = {"bytes": len(stream), "sha256": sha(stream)}
    return encode(message) + b"\n"


def check(path, receipt, verdict=None, result=None):
    require(receipt.is_file(), "response without prepared request")
    raw = path.read_bytes()
    info = json.loads(raw)
    before = receipt.read_bytes()
    prepared = json.loads(before)
    require(
        set(info)
        == {
            "schema",
            "trial",
            "prepared_sha256",
            "batch_sha256",
            "returncode",
            "stdout",
            "stderr",
        }
        and info["schema"] == "nc01-material-response/1"
        and type(info["trial"]) is int
        and info["trial"] == prepared["trial"]
        and info["prepared_sha256"] == sha(before)
        and info["batch_sha256"] == prepared["batch_sha256"]
        and type(info["returncode"]) is int
        and raw == encode(info) + b"\n",
        "different response or prepared request",
    )
    for stream in (info["stdout"], info["stderr"]):
        require(
            isinstance(stream, dict)
            and set(stream) == {"bytes", "sha256"}
            and type(stream["bytes"]) is int
            and stream["bytes"] >= 0
            and isinstance(stream["sha256"], str)
            and re.fullmatch("[0-9a-f]{64}", stream["sha256"])
            and (stream["bytes"] == 0) == (stream["sha256"] == sha(b"")),
            "invalid response stream",
        )
    if result is not None:
        require(raw == record(receipt, result), "changed material output")
    if verdict is not None and info["returncode"] != 0:
        reason = verdict.get("reason")
        require(
            verdict["accepted"] is False
            and isinstance(reason, str)
            and info["stderr"]
            == {"bytes": len(reason.encode()), "sha256": sha(reason.encode())},
            "material failure does not match verdict",
        )
    return info
