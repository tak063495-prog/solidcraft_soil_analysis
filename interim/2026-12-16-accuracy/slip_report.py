import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-convergence"))
from slip_space import chain_to, interval


def gather(folder, last, *, report_failures=False):
    history, head = chain_to(last)
    output = {"last": last, "chain": head, "sides": {}}
    failures = []
    for side in ("plus", "minus"):
        paths = json.loads((folder / f"cert{side}.json").read_bytes())
        if set(paths) != {"p8", "4", "5", "6"}:
            raise ValueError("different comparison paths")
        results = {}
        for depth, group in paths.items():
            rows = group["steps"]
            src = group["source"]
            if (
                src["chain"] != head
                or src["base"] != history[last]["sides"][side]["record"]
                or [row["step"] for row in rows] != list(range(830, last + 1))
            ):
                raise ValueError("different comparison source")
            for row in rows:
                for key in ("field", "signed"):
                    v = row[key]
                    data = "squares" if key == "field" else "signed_squares"
                    if interval(*row[data]) != v:
                        raise ValueError("different comparison bounds")
                    fine = row
                    while "coarse" in fine:
                        coarse = fine["coarse"]
                        raw = interval(*coarse[data])
                        if (
                            coarse[key] != raw
                            or coarse["step"] != row["step"]
                            or coarse["depth"] >= fine["depth"]
                            or max(fine[key]["lower_ppb"], raw["lower_ppb"])
                            > min(fine[key]["upper_ppb"], raw["upper_ppb"])
                        ):
                            raise ValueError("inconsistent refinement")
                        fine = coarse
                    if (
                        v["status"] == "exceeds"
                        and depth == "p8"
                        and row["step"] < 858
                        and v["lower_ppb"] >= 1000000
                    ):
                        continue
                    if (
                        report_failures
                        and row["step"] >= 858
                        and v["status"] == "exceeds"
                        and 1000000 < v["lower_ppb"] <= v["upper_ppb"]
                        and row.get("coarse", {}).get(key, {}).get("status")
                        == "exceeds"
                    ):
                        original = row["coarse"][key]
                        if not (
                            1000000
                            < original["lower_ppb"]
                            <= v["lower_ppb"]
                            <= v["upper_ppb"]
                            <= original["upper_ppb"]
                        ):
                            raise ValueError("inconsistent failed comparison")
                        failures.append(
                            {
                                "side": side,
                                "step": row["step"],
                                "path": depth,
                                "metric": key,
                                **v,
                            }
                        )
                        continue
                    if (
                        v["status"] != "below"
                        or not 0 <= v["lower_ppb"] <= v["upper_ppb"] <= 1000000
                    ):
                        raise ValueError("unresolved slip")
            results[depth] = {
                "source": src,
                "exceeds": {
                    k: [r["step"] for r in rows if r[k]["status"] == "exceeds"]
                    for k in ("field", "signed")
                },
                "endpoints": [r for r in rows if r["step"] >= 858],
                "maxima_ppb": {
                    k: max(v[k]["upper_ppb"] for v in rows) for k in ("field", "signed")
                },
            }
        output["sides"][side] = results
    if failures:
        output["failures"] = failures
    return output


if __name__ == "__main__":
    result = gather(Path(sys.argv[1]), int(sys.argv[2]))
    (HERE / "slip.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
