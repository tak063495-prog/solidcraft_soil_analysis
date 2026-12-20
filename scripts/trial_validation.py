"""Offline verification for the beta. Gates are distinct from research diagnostics."""

import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path

if __package__:
    from . import (
        trial_corrections,
        trial_cycle,
        trial_refinement,
        trial_response,
        trial_sectors,
    )
else:
    import trial_corrections
    import trial_cycle
    import trial_refinement
    import trial_response
    import trial_sectors

ROOT = Path(__file__).resolve().parents[1] / "interim"
HERE = ROOT / "2026-12-17-beta"
FILES = {
    "fixed-883.json": "17aca1eb8c9bba7d1388eaea918db34385cf43bd5d4331e571df50460e1ee626",
    "feedback-883.json": "8c1b5ad316f94658e6e64437dfd0ac3d3614129bc1b3f1798a3c08830c8e521b",
    "slip883.json": "a3b3829f8f37a592e33a78df4b6a43567e977c23b8646a6a0b53e105dd1afcca",
    "split883plus.json": "7dcfbb35774084edc0fd44008459d7ae60672216eebb8b1862daa6d9ee080b5a",
    "split883minus.json": "4bc6c2fd71f002390c9a1b118d77aea0f9173a8688d0b42de85111adf8e696cf",
    "joint-minus.json": "0248e2e3a6b0ff756464e3d9540fdb0988e056dda1e2565860a96b0b41c3ffc0",
    "joint-plus.json": "5e56480cfd930e7666fa5b1aaec711011310a26fbae2718990d74320ce72bc48",
    "passed.json": "a59f8de348f80ddbe1fb380af7cc132387a8be8b598c93b32729477643aa1769",
    "directional-baseA.json": "3cfc092165790b40df458771513271869bb37d02df0b7c2d63dd32c3e7343502",
    "directional-deep.json": "84b059cbff22ede8bfc27086da1f4a36b65f396c5663dabf3bcc2166ef344eac",
    "fixed-882.json": "a8a69716dfb27beb74d1549bcd2b7cf28eb9c5e355d3c780df1b9a0aef1932a1",
    "feedback-882.json": "3ff929ae8aa5814afc9239cf4acd82bd84d042a1c436df94fc39e5dfcbb0c732",
    "slip882.json": "fc004dbf47733ee999c3d30f736680160c746a8ea06b6cc2d1f0eb2485ec9aa5",
    "split882plus.json": "8d29904f9136e798af1c1f38c25ba8e50b3ac64ff130464964054d50842db19d",
    "split882minus.json": "9c81e9547c9d6ed10f2b885a72792bd3c1e1637cb2a8b0d1f98609ec3a69670c",
    "local-baseA.json": "061892f2890d266d2f0864236a790dc270771f733c55b84d3b6ad968a851e8ff",
    "local-deep.json": "8bd3b0ad61f8d01f152ef36e7134d27e6cd5e513d30343d263d33bb40fc5f9e1",
    "prefix-minus.json": "9bcff3cc749fe7627928e2990db04e5d8ef11aa3d48f01af3eec16299f73d3fc",
    "prefix-plus.json": "c9799c09351f98e18e8946f81c98546c9b2c05a1d196f9b16f4376a7ae566cf2",
    "fixed-881.json": "f25133d20d92c5f04440fc2b2fdafe4d0f5d2262db11ecc7118d541a4fe61d07",
    "feedback-881.json": "36c45e5509b5f34f6eecb4fca5754b9686a2333c5a6bafa555181522d607328d",
    "response.json": "7d59fd7dbcde8ead64816e2f7831e479baae182ba5185499ab726e94946d9b0b",
    "halves.json": "f9c37bb65688c032b8383438bc6610b651bd6b992716acf7e5c8d53df14049ba",
    "slip881.json": "765997f8784403662a62b7a0b6d9453dfccea5a2d6c17923ca0269c4204dc3a6",
    "split881plus.json": "2c1bbfd653fb18130ef62e3750049e4aa98c3fd3d105ca237c6f7738944eeafb",
    "split881minus.json": "f6fc587170e39519cc696a755762671d8b013f5274cb92c32e4a8346244444bc",
    "terminal-trial.json": "6ec848297cf3a368a5511b8c00075022ad5c942075d23561b5b1d4156aa2e8a1",
    "fixed-879.json": "b1a5f98ace64e2bbeb7758916277b632353a3dfaeb500dc14402825cdfd47355",
    "fixed-880.json": "df49395944a15146a0f5fa974063102cb8722b173d65d961d5255a0e085a61dc",
    "feedback-879.json": "0884bbee46bbe74aa59854c09dda0f19e215da9ebf3c54315139b16bda3fc49e",
    "feedback-880.json": "eaf66967f90271f3d57b4adbf324d9d14cfcbbb2709229cb72def7f2946431d6",
    "slip880.json": "56dfb4c818e195e17d78a54612f733651e3f85e9ca983549fc742e1df35cf2e0",
    "split8plus.json": "fb196b4ada55af16bfca52e2f4847da88344e5f24053d654c03aca217deb4cf2",
    "split8minus.json": "7855040830f7314cdd7385b83549230713f5fabcda8339b77fea542a2e2db2b5",
    "probes3-minus.json": "b9e5290bb787581f9cf13926594238d7d16c4c184b39ad7656fe07cfb8934e7d",
    "probes3-plus.json": "b904465f18dd8a833e02eb0fd0aed2b6d6daaade64274ce1e0f8c87315d8c306",
    "probes4-minus.json": "0655378e23f3a9f756712d73338ad4bb87618fbf8e630958c50478d50a3f48f6",
    "probes4-plus.json": "e3396d53d6f0acfc27eb9c2a5b6096e1e8739b978c87088c787ed7b0cb3463b5",
    "turning.json": "6b5920c405f0fc64750157adafaebc4977fe7149654d1c1a06dec1e645f64df2",
    "roots.json": "dd44817a94b6f2d050661fadd93f3378840523d217ebe64a5ceac60122027d56",
    "after.json": "e76448890a249c026b1bd313e4635abbe178a29757ad31fad4484b2e36feea8f",
    "whole-minus.json": "afb892102c7ab8bd32902213d946ff17f08df67483f406a880a053f52d87ec08",
    "whole-plus.json": "c5059e7390cec3940cd03d7de5d729f82f7d3e238d106007264eb468c9f7c6d3",
    "fixed-878.json": "51a8a3432cbd048c64fe90832195d1a4d127bc92aa88bd11cd8f5f46cd80ff87",
    "slip878.json": "c4e3b67ffe26ebbe5b21f5c53725f063d786a33a3ed87c94eb865bbe41a002cf",
    "opening-plus.json": "55c9f2154ce822f57672949c2dffae64571772bb0d7c4b78c25ba22bcd665823",
    "opening-minus.json": "3a45731857bdc94269400c60dec148731036124c22ae26d209d05e7b36e1643e",
    "fixed-877.json": "ed3ed49122eeebb4c01a893d8dbe219e90c42eddfb1d3dc6bd00357f77e02964",
    "feedback-878.json": "baa413cb8c64fb29d140d25eefc37418f20f45b4231bed8c30f2d31075334daa",
    "slip877.json": "592db801457d5d413a51b3644b9d2b671033a59430ed2ce0524975e6c37afd45",
    "turns.json": "f2dd1aca540059e94810bdad23d5eb21262a4d5de9e9739e8bd53432b16b0966",
    "fine-plus.json": "e3bcf4637211a3ae9393b686ae66bb2d906baf48e3e83ed81948b7610afb23a2",
    "fine-minus.json": "117c38b8cd960944de20a51e37dfdcb6b34774250ee6f8eaf9346254272035a3",
    "shift-plus.json": "61c56830e8da9b2ca207f114a57f7402057d4a8c83a34679909fc55b08c8ddc1",
    "shift-minus.json": "633f5be0e10a8c84f77315e7f7f271b3e69b8d77a66698bf4d2bb362b41023b2",
    "diagnostic.json": "42404bfeefed5725b49dce77a43c4e208db9de564e219b75b922ae1e5cff1148",
    "mixed.json": "0abe8a985b993d8a58695dab69794c12d8db2359e3c002f9ca6752d452e531a4",
    "normal-plus.json": "ce70a9f1928207183b571ba18cb1494f0aea9fe5efce3dc94f786a94b2405e2c",
    "normal-minus.json": "565cf2d365e868cf5807292def74e68d943ab7c8655db2124d406a6e0204a204",
    "cycles.json": "385261c0f97a352f57a276d8cf68ba92793cc8561723aa25e099d38fb539f663",
    "bisection.json": "68171f18442fc4de7fe925dd82a611bff5576909ab3837c56d42507f3946df7a",
    "adaptive.json": "abe7ff1bf5d05641f345a5cfb460069a0ad1e98a1dea10c7245c022a8043d44d",
    "sources.json": "fb46f9b504702ab4ca35659cb30e01cdd476d04cf948ace83b14313ec45a8b07",
    "local.json": "9eeb09e085a63137fcb93dc2a70c3d041a243d4fa276d75421245911dc4c6036",
    "paths.json": "ffb7660b0eba4073d1644017afd3d884fdd2e087b17ec4764ec0154f7c33fc2c",
    "spatial.json": "68a994df03a702d2fe54245af8e6ba8f2fc50b8031de5f1877904c2550e82993",
    "fixed-868.json": "5c39b8d2b5d9e6737716aeb43da12a356317d5777fa7a1e53273205019cb58ea",
    "studies.json": "a0b70abd0e2c51bf842cd0af9a4a981ca5f21e708d014ccd9e8b6e8404d0263e",
    "sectors.json": "412d6ce4c664083652f5ec9f6cde427a9e99fbe58ed342346953c80caf23f49d",
    "boundary.json": "8f3a26009320ceb515734654fe64bf54a46cb8913553f4403f0eba4ad642f154",
    "refined130.json": "d5c2c7ac9178b3cd526645647a80a4cd38355e7e3e26b5179bfc3e530fe4bcad",
    "schedule.json": "934482db721bde4381cf9b9a0e01f9aacc650c5a709230166f35458915bc70d1",
    "bisected.json": "109e6f82eedbd69d972d4d1f3fbc75037bc43f65e47d5107586fd1d6d1845383",
    "gravity.json": "ba79cc7947cc2734ec870a468a93956e3441d7a9c9fde2a60c56a5eea4a7090d",
    "nested.json": "d0b99d3188254aec4917ac8cdbe53d3ba6402243c28e70a9342063705b3b83fb",
    "fixed-876.json": trial_corrections.HEAD,
    "slip.json": "5635c80372aef8764b7847d26727c3a3040cfee640e42108e82bc8af73ac804d",
    "feedback-877.json": "ede6dce2dda794f18e27f8be33596cbc02c2571088a32fc952b9ab2bae741377",
    "fixed.json": "7b2ce1024712d9b4a8a253b8922a6817e5964c0b2200b7b14f60b8a428bba2de",
    "pairs.json": "992e44b480641df48433103d689e862f9b3a320a2d130b69a46f312397544478",
    "displacement.json.gz": "94671944e36ac771406641fc1ca2c8febe108d3b4bb07caa754fcff91c2c416a",
    "static.json": "fc7596a84033796162fe9113fd6329fcb2c36ca63ced336775b6144c0f8ba503",
    "contact.json.gz": "80a5dbd2a7753a4bd107f1a29e1e2921c57e5cbe02228d254fb9b982cc0259dc",
    "controls.json": "f1b549d454573a89ae0bad8c4ccea174caf6c14bb87ffdc2fbb67d0d8ac134ee",
    "slope.json": "6644e34a345e2c3c52cb74e7381b8fa97cfb9124b73f9ddc2c4844611abc2198",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def evidence(name):
    home = ROOT / "2026-12-17-continuation" if name == "slope.json" else HERE
    if name in {
        "fixed-868.json",
        "fixed-876.json",
        "feedback-877.json",
        "fixed-877.json",
        "fixed-878.json",
        "feedback-878.json",
        "fixed-879.json",
        "feedback-879.json",
        "fixed-880.json",
        "fixed-881.json",
        "fixed-882.json",
        "fixed-883.json",
        "feedback-883.json",
        "feedback-882.json",
        "feedback-881.json",
        "feedback-880.json",
    }:
        home = ROOT / "2026-12-12-contact-trace" / "contact-travel"
    if name in {"displacement.json.gz", "pairs.json", "fixed.json"}:
        home = ROOT / "2026-12-17-rc"
    if name in {
        "gravity.json",
        "bisected.json",
        "schedule.json",
        "refined130.json",
    }:
        home = ROOT / "2026-12-17-rc3"
    if name == "boundary.json":
        home = ROOT / "2026-12-20-rc4"
    if name in {"sectors.json", "studies.json"}:
        home = ROOT / "2026-12-20-rc5"
    if name in {"spatial.json", "paths.json"}:
        home = ROOT / "2026-12-20-rc6"
    if name in {"local.json", "adaptive.json", "sources.json", "slip.json"}:
        home = ROOT / "2026-12-20-rc7"
    if name in {
        "bisection.json",
        "normal-plus.json",
        "normal-minus.json",
        "cycles.json",
        "mixed.json",
        "diagnostic.json",
        "shift-plus.json",
        "shift-minus.json",
    }:
        home = ROOT / "2026-12-20-rc8"
    if name in {
        "opening-plus.json",
        "opening-minus.json",
        "fine-plus.json",
        "fine-minus.json",
        "slip877.json",
        "slip878.json",
        "turns.json",
    }:
        home = ROOT / "2026-12-20-rc9"
    if name in {
        "terminal-trial.json",
        "probes3-plus.json",
        "probes3-minus.json",
        "probes4-plus.json",
        "probes4-minus.json",
        "turning.json",
        "roots.json",
        "after.json",
        "whole-plus.json",
        "whole-minus.json",
        "split8plus.json",
        "split8minus.json",
        "slip880.json",
    }:
        home = ROOT / "2026-12-20-rc10"
    if name in {
        "response.json",
        "halves.json",
        "slip881.json",
        "split881plus.json",
        "split881minus.json",
    }:
        home = ROOT / "2026-12-20-rc11"
    if name in {
        "local-baseA.json",
        "local-deep.json",
        "prefix-plus.json",
        "prefix-minus.json",
    }:
        home = ROOT / "2026-12-20-rc12"
    if name in {"slip882.json", "split882plus.json", "split882minus.json"}:
        home = ROOT / "2026-12-20-rc12"
    if name in {"directional-baseA.json", "directional-deep.json"}:
        home = ROOT / "2026-12-20-rc13"
    if name == "passed.json":
        home = ROOT / "2026-12-20-rc13"
    if name in {
        "slip883.json",
        "split883plus.json",
        "split883minus.json",
        "joint-plus.json",
        "joint-minus.json",
    }:
        home = ROOT / "2026-12-20-rc13"
    if name == "nested.json":
        home = ROOT / "2026-12-17-rc2"
    filename = {
        "split881plus.json": "split8plus.json",
        "split881minus.json": "split8minus.json",
        "split883plus.json": "split8plus.json",
        "split883minus.json": "split8minus.json",
        "split882plus.json": "split8plus.json",
        "split882minus.json": "split8minus.json",
        "terminal-trial.json": "diagnostic.json",
        "slip877.json": "slip.json",
        "turns.json": "bisection.json",
    }.get(name, name)
    raw = (home / filename).read_bytes()
    if name.endswith(".json"):
        raw = raw.replace(b"\r\n", b"\n")
    require(
        hashlib.sha256(raw).hexdigest() == FILES[name],
        f"changed verification file {name}",
    )
    return json.loads(gzip.decompress(raw) if name.endswith(".gz") else raw)


def history(case):
    F, steps = case["factor"], case["steps"]
    rows, rust = case["history"], case["rust"]
    require(
        0 < len(rows) == rust["increments"]
        and 0 <= rust["relative_free_residual"] < 1e-9
        and 0 <= rust["reaction_error_kn"] < 1e-6
        and 0 <= rust["stress_error_kpa"] < 1e-8,
        "unverified path",
    )
    last = 0.0
    for p, mm, residual in rows:
        require(
            0 < p - last <= 1 / steps
            and p <= 1
            and math.isfinite(mm)
            and mm >= 0
            and 0 <= residual < 1.0e-9,
            f"unverified increment F={F}",
        )
        last = p
    require(last == rust["progress"], "different terminal load")
    return last == 1.0


def bisected(raw, source, mesh):
    case = raw["refined"]
    require(
        raw["mesh"] == mesh
        and raw["source"] == source["sha256"]
        and case["factor"] == source["factor"] == 1.24
        and (source["steps"], case["steps"]) == (16, 32)
        and history(source)
        and history(case),
        "unverified refined path",
    )
    knots = {r[0] for r in case["history"]}
    p = 0.0
    for q, *_ in source["history"]:
        require({q, (p + q) / 2} <= knots, "missing refinement step")
        p = q
    diff = raw["difference"]
    require(
        all(math.isfinite(diff[k]) and diff[k] >= 0 for k in ("relative", "max_mm"))
        and type(diff["peak_point"]) is int
        and 0 <= diff["peak_point"] < 661,
        "invalid refinement comparison",
    )
    return raw


def schedule(raw, coarse, middle, mesh):
    cases = raw["paths"]
    expect = {
        "grid124": (1.24, 64),
        "grid125": (1.25, 32),
        "grid130": (1.30, 32),
        "grid135": (1.35, 32),
        "half124guide": (1.24, 32),
    }
    require(
        raw["mesh"] == mesh
        and raw["source"] == coarse["sha256"]
        and raw["middle"] == middle["sha256"]
        and set(cases) == set(expect),
        "wrong schedule",
    )
    for name, (factor, n) in expect.items():
        trial = cases[name]
        require(
            (trial["factor"], trial["steps"]) == (factor, n),
            "changed schedule condition",
        )
        full = history(trial)
        require(full == (name != "grid135"), "changed completion")
        knots = {v[0] for v in trial["history"]}
        p = 0.0
        for t, *_ in (middle if n == 64 else coarse)["history"]:
            require(
                all(
                    k in knots
                    for k in ((p + t) / 2, t)
                    if k <= trial["rust"]["progress"]
                ),
                "missing load target",
            )
            p = t
    diff = raw["difference"]
    require(
        all(math.isfinite(diff[k]) and diff[k] >= 0 for k in ("relative", "max_mm"))
        and type(diff["peak_point"]) is int
        and 0 <= diff["peak_point"] < 661,
        "invalid difference",
    )
    return raw


def refinement130(raw, coarse, mesh):
    fine = raw["refined"]
    require(
        raw["mesh"] == mesh
        and raw["original"] == coarse["sha256"]
        and coarse["factor"] == fine["factor"] == 1.30
        and (coarse["steps"], fine["steps"]) == (32, 64)
        and history(coarse)
        and history(fine),
        "different F=1.30 refinement",
    )
    actual = [r[0] for r in fine["history"]]
    target = []
    p = 0.0
    for t, *_ in coarse["history"]:
        target.extend(((p + t) / 2, t))
        p = t
    require(actual == target, "missing F=1.30 midpoint")
    diff = raw["fixed_difference"]
    require(
        all(math.isfinite(diff[k]) and diff[k] >= 0 for k in ("relative", "max_mm"))
        and type(diff["peak_point"]) is int
        and 0 <= diff["peak_point"] < 661,
        "invalid fixed-strength comparison",
    )
    return {"path": fine, "difference": diff}


def required_loads(parent, path):
    knots = {row[0] for row in path["history"]}
    p = 0.0
    for t, *_ in parent["history"]:
        require(
            all(x > path["rust"]["progress"] or x in knots for x in (t, (p + t) / 2)),
            "missing load target",
        )
        p = t


def verify_change(change, complete):
    require((change is not None) == complete, "difference requires both paths")
    if complete:
        require(
            all(
                math.isfinite(change[k]) and change[k] >= 0
                for k in ("relative", "max_mm")
            )
            and type(change["peak_point"]) is int
            and 0 <= change["peak_point"] < 661,
            "invalid change",
        )


def refinement_checks(data, studies, boundary):
    paths = data["paths"]
    restarts = {
        "branch57": ["limit135", 57],
        "branch62": ["limit135", 62],
        "extend62": ["branch62", 62],
        "guards60": ["branch62", 60],
        "guards62": ["extend62", 62],
        "joint62": ["extend62", 62],
    }
    pairs = {"half1345": "grid1345", "halfGuard": "guards62", "halfJoint": "joint62"}
    require(
        data["mesh"] == studies["mesh"] == boundary["mesh"]
        and data["parents"] == restarts
        and data["best"] == "guards62"
        and set(paths)
        == {"grid1345", "limit135", "resume135", "again", *restarts, *pairs}
        and paths["limit135"] == boundary["paths"]["limit135"]
        and paths["grid1345"] == studies["paths"]["grid1345"]
        and set(data["shared"]) == set(data["comparison"]) == set(pairs),
        "unexpected load paths",
    )
    for name, (parent, keep) in restarts.items():
        path = paths[name]
        base = paths[parent]
        reached = history(path)
        require(
            path["factor"] == 1.35
            and path["steps"] == 16
            and len(path["history"]) == len(base["history"]) == 68
            and base["history"][:keep] == path["history"][:keep]
            and path["rust"]["progress"] > base["rust"]["progress"]
            and (reached or name not in ("guards62", "joint62")),
            "wrong F=1.35 restart",
        )
    verify_change(data["final"], True)
    again = paths["again"]
    require(
        history(again)
        and (again["factor"], again["steps"]) == (1.35, 16)
        and [t for t, *_ in again["history"]]
        == [t for t, *_ in paths["guards62"]["history"]],
        "restart used different loads",
    )
    verify_change(data["repeat"], True)
    later = paths["resume135"]
    history(later)
    require(later["factor"] == 1.35 and later["steps"] == 64, "wrong strength")
    required_loads(paths["grid1345"], later)
    for key, source in pairs.items():
        fine, coarse = paths[key], paths[source]
        require(
            fine["factor"] == coarse["factor"] and fine["steps"] == 2 * coarse["steps"],
            "wrong subdivision",
        )
        full = history(fine)
        required_loads(coarse, fine)
        shared = data["shared"][key]
        rows = shared["rows"]
        knots = {t for t, *_ in fine["history"]}
        require(
            shared["parent"] == source
            and rows
            and [row["load"] for row in rows]
            == [p for p, *_ in coarse["history"] if p in knots],
            "unexpected comparison loads",
        )
        for row in rows:
            verify_change(row, True)
        final = data["comparison"][key]
        verify_change(final, full)
        if full:
            require(rows[-1] == {"load": 1.0, **final}, "wrong full-load comparison")
    return data


def studies(data, prior, coarse):
    paths = data["paths"]
    before = prior["paths"]
    parents = {
        "thirds": "grid134",
        "guidedA": "grid134",
        "biasedA": "grid134",
        "halfB": "alt134",
        "quarterB": "halfB",
    }
    expected = {
        "grid134": (1.34, 32),
        "alt134": (1.34, 32),
        "grid1345": (1.345, 32),
        "fromB": (1.35, 64),
        "coarse39": (1.35, 16),
        "guided135": (1.35, 16),
        **{key: (1.34, 128 if key == "quarterB" else 64) for key in parents},
    }
    require(
        data["mesh"] == prior["mesh"]
        and data["source"] == prior["source"] == coarse["sha256"]
        and set(paths) == set(expected)
        and set(data["comparisons"]) == set(data["common"]) == set(parents)
        and all(paths[k] == before[k] for k in ("grid134", "alt134"))
        and data["response"]
        == {"source": before["limit135"]["sha256"], "samples": 54, "attempts": 30},
        "different study inputs",
    )
    for key, path in paths.items():
        require(
            (path["factor"], path["steps"]) == expected[key],
            "wrong fixed strength or step",
        )
        complete = history(path)
        if key == "grid1345":
            require(complete, "incomplete F=1.345")
        if key in parents:
            base = paths[parents[key]]
            require(history(base), "incomplete source")
            required_loads(base, path)
            final = data["comparisons"][key]
            verify_change(final, complete)
            table = data["common"][key]
            loads = {t for t, *_ in path["history"]}
            rows = table["rows"]
            require(
                table["parent"] == parents[key]
                and rows
                and [row["load"] for row in rows]
                == [t for t, *_ in base["history"] if t in loads],
                "different common loads",
            )
            for row in rows:
                verify_change(row, True)
            if complete:
                require(
                    rows[-1] == {"load": 1.0, **final}, "different full gravity result"
                )
        if key in ("grid1345", "fromB"):
            required_loads(coarse if key == "grid1345" else paths["alt134"], path)
    for name, size in (
        ("thirds", 168),
        ("guidedA", 168),
        ("biasedA", 169),
        ("halfB", 121),
        ("coarse39", 39),
        ("guided135", 64),
    ):
        src = before["limit135" if expected[name][0] == 1.35 else "fine134"]
        require(
            paths[name]["history"][:size] == src["history"][:size], "changed restart"
        )
    return data


def boundary(data, coarse, mesh):
    paths = data["paths"]
    expected = {f"grid{f}": (f / 100, 32, coarse) for f in range(131, 135)}
    expected.update(
        {f"fine{f}": (f / 100, 64, paths[f"grid{f}"]) for f in range(131, 135)}
    )
    expected.update(
        test135=(1.35, 64, paths["grid133"]),
        limit135=(1.35, 16, None),
        another135=(1.35, 64, paths["grid132"]),
        alt134=(1.34, 32, coarse),
    )
    diff = data["comparisons"]
    require(
        data["mesh"] == mesh
        and data["source"] == coarse["sha256"]
        and history(coarse)
        and set(paths) == set(expected)
        and set(diff) == {"131", "132", "133", "134"},
        "different boundary paths",
    )
    alt = data["alternative"]
    require(
        history(paths["alt134"])
        and paths["alt134"]["history"][:55] == paths["grid134"]["history"][:55]
        and all(math.isfinite(alt[k]) and alt[k] >= 0 for k in ("relative", "max_mm"))
        and type(alt["peak_point"]) is int
        and 0 <= alt["peak_point"] < 661,
        "different cutback comparison",
    )
    for key, (f, n, parent) in expected.items():
        path = paths[key]
        require(
            (path["factor"], path["steps"]) == (f, n),
            "different fixed strength or step size",
        )
        complete = history(path)
        require(complete or not key.startswith("grid"), "incomplete source")
        if parent:
            required_loads(parent, path)
        if key.startswith("fine"):
            verify_change(diff[key[4:]], complete)
    return data


def gravity(raw, mesh):
    factors = (121, 123, 124, 125, 130)
    require(
        raw["mesh"] == mesh
        and set(raw["differences"]) == {str(k) for k in factors}
        and len(raw["paths"]) == 2 * len(factors),
        "wrong fixed-strength mesh or cases",
    )
    result = []
    for f in factors:
        trials = []
        complete = []
        for n in (16, 32):
            case = raw["paths"][f"cross{f}s{n}k0"]
            require(
                (case["factor"], case["steps"]) == (f / 100, n),
                "different fixed-strength path",
            )
            complete.append(history(case))
            trials.append(case)
        diff = raw["differences"][str(f)]
        require(
            trials[0]["sha256"] != trials[1]["sha256"]
            and [r[0] for r in trials[0]["history"]]
            != [r[0] for r in trials[1]["history"]],
            "duplicate load path",
        )
        require((diff is not None) == all(complete), "incomplete displacement pair")
        if diff is not None:
            require(
                all(
                    math.isfinite(diff[k]) and diff[k] >= 0
                    for k in ("relative", "max_mm")
                )
                and type(diff["peak_point"]) is int
                and 0 <= diff["peak_point"] < 661,
                "invalid displacement difference",
            )
        result.append({"factor": f / 100, "paths": trials, "difference": diff})
    return result


def slope(controls, fixed, static):
    require(
        controls["mesh"] == fixed["mesh"] == static["mesh"]
        and fixed["diagonal"] == "original"
        and fixed["mode"] == "fixed"
        and not fixed["midpoints"]
        and fixed["points_per_element"] == 3
        and fixed["elements"] == static["elements"] == 6400
        and static["points"] == 19200
        and static["free"] == 25680
        and static["F"] == 1.35
        and static["source"] == fixed["sha256"],
        "different benchmark",
    )
    cases = controls["cases"]
    require(
        [(t["factor"], t["steps"]) for t in cases]
        == [(1.0, 16), (1.0, 32), (1.2, 16), (1.2, 32), (1.3, 16)],
        "missing strength or step",
    )
    full = [history(t) for t in cases]
    # Only the unreduced case is a required displacement control.
    require(all(full[:2]), "baseline gravity check incomplete")
    for j, level in enumerate(("100", "120")):
        available = all(full[j * 2 : j * 2 + 2])
        change = controls["step_change"].get(level)
        require(
            (available and change is not None and math.isfinite(change) and change >= 0)
            or (not available and change is None),
            "inconsistent increment sensitivity",
        )
    require(all(r[1] == 1.35 for r in fixed["history"]), "not at prescribed strength")
    limit = {
        "factor": 1.35,
        "steps": 16,
        "history": [[p, mm, err] for p, _, mm, err in fixed["history"]],
        "rust": fixed["rust"],
    }
    history(limit)
    section = static["section"]
    witness = section["exclusion"]
    require(
        witness["factor_milli"] == 1398
        and 0 < int(witness["work_upper_ticks"]) < int(witness["gravity_ticks"])
        and all(
            0 < section["support"][str(f)]["max_yield_ratio_upper"] < 1
            for f in (1350, 1375)
        ),
        "invalid static bracket",
    )
    discrete, check = static["stress_only"], static["independent"]
    require(
        static["original"]["load_fraction"] == fixed["rust"]["progress"]
        and discrete["load_fraction"] == 1
        and 0 <= discrete["residual"] < 1e-9
        and 0 <= check["relative_residual"] < 1e-9
        and check["yield_max_kpa"] < 0
        and discrete["max_yield_function_kPa"] < 0
        and discrete["over_1e_minus_8"] == 0
        and math.dist(check["reaction_kn"], [0, 4400]) < 1.0e-6,
        "static check failed",
    )
    return {
        "paths": cases + [limit],
        "change": controls["step_change"],
        "static": static,
    }


def contact(c):
    require(
        c["steps"] == sum(c["stages"]) == 4156
        and c["zero"] == 829
        and c["relative_ppb"] == 10**6
        and c["small_fm"] == 10**9
        and c["limit_fm"] == 10**6
        and c["strict_end"] == 869,
        "unexpected contact protocol",
    )
    for side in ("plus", "minus"):
        for key in ("d4", "d5"):
            data = c["series"][side][key]
            require(
                len(data) == 3327 and all(len(r) == 2 for r in data),
                "missing increment",
            )
            for j in range(2):
                limits = c["stats"][side][key][j]
                group = [r[j] for r in data]
                require(
                    all(
                        len(v) == 3
                        and all(type(n) is int and 0 <= n < 2**53 for n in v)
                        for v in group
                    ),
                    "invalid contact bound",
                )
                small = [a for _, a, r in group if r < c["small_fm"]]
                passed = sum(
                    p <= c["relative_ppb"]
                    and (r >= c["small_fm"] or a <= c["limit_fm"])
                    for p, a, r in group
                )
                require(
                    passed == limits["passed"]
                    and len(small) == limits["small"]
                    and max(small, default=0) == limits["worst"]
                    and max(v[0] for v in group)
                    == limits["peak"]
                    == group[limits["step"] - 830][0],
                    "different contact totals",
                )
                if key == "d5":
                    require(passed == len(group), "incomplete d5 check")
    return c


def continuous(proof, slip, baseline, *, end=876):
    require(
        baseline["strict_end"] == 869
        and end in (876, 877, 878, 880, 881, 882, 883)
        and proof["step"] == slip["last"] == end
        and proof["units"] == 10**18
        and slip["chain"] == FILES[f"fixed-{end}.json"]
        and set(slip["sides"]) == set(proof["sides"]) == {"plus", "minus"},
        "wrong contact endpoint",
    )
    results = {}
    for side, path in proof["sides"].items():
        force = path["after"]
        require(
            force["status"] == "below"
            and 0 <= force["history_upper"] <= force["upper"] < 10**8
            and 0 <= path["factor_ppb"] < 10**9
            and path["fixed_correction"]
            and len(path["correction"]) == 600
            and path["change_upper"] + path["corrected_error_upper"] <= 10**9,
            "uncertified contact correction",
        )
        group = slip["sides"][side]["5"]
        require(
            group["source"]["chain"] == slip["chain"]
            and group["source"]["base"] == path["record"]
            and [v["step"] for v in group["endpoints"]] == list(range(858, end + 1)),
            "different contact trajectory",
        )
        final = group["endpoints"][-1]
        require(
            all(
                final[m]["status"] == "below"
                and 0 <= final[m]["lower_ppb"] <= final[m]["upper_ppb"] <= 10**6
                for m in ("field", "signed")
            ),
            "unresolved d5 comparison",
        )
        results[side] = {
            "residual": force["upper"],
            "field": final["field"]["upper_ppb"],
            "signed": final["signed"]["upper_ppb"],
        }
    require(
        any(
            f["step"] == 864
            and f["path"] == "p8"
            and f["side"] == "minus"
            and f["metric"] == "field"
            and f["lower_ppb"] > 10**6
            for f in slip["failures"]
        ),
        "missing P8 exception",
    )
    return {"step": proof["step"], "results": results}


def incoming(proof, step):
    require(set(proof) == {"plus", "minus"}, "missing feedback direction")
    result = {}
    for side, row in proof.items():
        require(
            row["step"] == step + 1
            and row["side"] == side
            and row["prior"] == FILES[f"fixed-{step}.json"]
            and "after" not in row
            and type(row["history_upper"]) is int
            and 0 <= row["history_upper"] <= row["original"],
            "different incoming history",
        )
        result[side] = row["history_upper"]
    return result


def check_stages(path):
    r = path["rust"]
    h = path["history"]
    require(
        path["mode"] == "reduction"
        and path["diagonal"] == "original"
        and path["elements"] == 6400
        and path["points_per_element"] == 3
        and not path["midpoints"]
        and r["progress"] == 1
        and len(h) == r["increments"]
        and 0 <= r["relative_free_residual"] < 1e-9
        and 0 <= r["stress_error_kpa"] < 1e-8
        and 0 <= r["reaction_error_kn"] < 1e-6,
        "unverified reduction path",
    )
    last_p, last_f = 0.0, 1.0
    for p, f, mm, err in h:
        require(
            (
                (0 < p - last_p <= 1 / 32 and p <= 1 and f == last_f)
                or (p == last_p == 1 and f > last_f)
            )
            and math.isfinite(mm)
            and mm >= 0
            and 0 <= err < 1e-9,
            "invalid reduction sequence",
        )
        last_p, last_f = p, f
    require(last_p == 1 and last_f > 1, "missing reduction phase")
    return h


def additional(d, slope):
    cases = d["cases"]
    require(
        d["mesh"] == slope["static"]["mesh"]
        and [(v["name"], v["factor"], v["steps"]) for v in cases]
        == [
            ("plane125s16", 1.25, 16),
            ("plane130s32", 1.3, 32),
            ("plane130s64", 1.3, 64),
            ("direct130", 1.3, 16),
            ("return130", 1.3, 16),
            ("guard130", 1.3, 16),
        ],
        "different controls",
    )
    for test in cases:
        history(test)
    base = slope["paths"]
    slope["paths"] = base[:4] + cases[:1] + [base[4]] + cases[1:3] + base[5:]
    targets = {"reductions40": 1.30, "reductions80": 1.30, "restart135": 1.35}
    require(set(d["staged"]) == set(targets), "missing reduction trial")
    for name, path in d["staged"].items():
        check_stages(path)
        require(
            path["history"][-1][1] <= targets[name], "overshot prescribed reduction"
        )
    return {"other": cases[3:], "staged": d["staged"], "targets": targets}


def reduction(d, mesh):
    require(
        d["mesh"] == mesh and [p["target"] for p in d["pairs"]] == [1.3, 1.33, 1.3375],
        "wrong reduction targets",
    )
    names = []
    for pair in d["pairs"]:
        branches = pair["paths"]
        coarse, fine = pair["step_counts"]
        n = pair["common"]
        require(
            n > 0
            and 0 < coarse < fine
            and 0 <= pair["peak_point"] < 661
            and all(
                math.isfinite(x) and x >= 0
                for x in (pair["relative"], pair["max_change_mm"])
            ),
            "invalid refinement",
        )
        ref = None
        for name, steps in zip(branches, (coarse, fine), strict=True):
            names.append(name)
            path = d["paths"][name]
            h = check_stages(path)
            require(len(h) == n + steps, "different increment count")
            require(
                h[n - 1][:2] == [1, pair["start"]]
                and h[-1][1] == pair["target"]
                and (ref is None or ref == h[:n]),
                "different reduction prefix or endpoint",
            )
            ref = h[:n]
    require(
        len(set(names)) == len(names) == len(d["paths"]), "duplicate reduction records"
    )
    return d


def nested(d, additional, mesh):
    """Compare only equilibrated samples at shared, actually visited factors."""
    n = d["gravity"]
    paths = d["paths"]
    base = additional["staged"]["reductions40"]
    first = paths["reductions40"]
    require(
        d["mesh"] == mesh and n == 33 and all(first[k] == v for k, v in base.items()),
        "different nested baseline",
    )
    knots = [r[1] for r in base["history"][n - 1 :]]
    selected = []
    for name, case in paths.items():
        h = check_stages(case)
        factors = [r[1] for r in h[n - 1 :]]
        count = case["divisions"]
        require(
            type(count) is int
            and count in (1, 2, 4, 8)
            and h[:n] == base["history"][:n]
            and 1 < factors[-1] <= knots[-1]
            and len(h) - n == case["steps"],
            "wrong gravity or reduction count",
        )
        maximum = max(b - a for a, b in itertools.pairwise(factors))
        require(
            case["max_delta"] == maximum and maximum <= 0.025 / count + 5e-16,
            "wrong reduction step",
        )
        for a, b in itertools.pairwise(knots):
            for j in range(1, count + 1):
                v = b if j == count else a + (b - a) * j / count
                require(v > factors[-1] or v in factors, "missing nested knot")
        if case["selected"]:
            selected.append(name)
    require(
        [paths[k]["divisions"] for k in selected] == [1, 2, 4, 8]
        and len(d["comparisons"]) == 3,
        "missing refinement",
    )
    for i, pair in enumerate(d["comparisons"]):
        require(pair["paths"] == selected[i : i + 2], "different levels")
        stop = min(paths[key]["history"][-1][1] for key in pair["paths"])
        require(
            [r["F"] for r in pair["rows"]] == [k for k in knots[1:] if k <= stop],
            "missing or extrapolated state",
        )
        for r in pair["rows"]:
            require(
                0 <= r["peak_point"] < 661
                and all(
                    math.isfinite(r[k]) and r[k] >= 0 for k in ("relative", "max_mm")
                ),
                "invalid point comparison",
            )
    same = d["same_count"]
    require(
        paths["fourD"]["steps"] == paths["fourE"]["steps"]
        and all(
            paths[name]["history"][-1][1] == 1.3 and paths[name]["divisions"] == 4
            for name in ("fourD", "fourE")
        )
        and all(math.isfinite(same[k]) and same[k] >= 0 for k in ("relative", "max_mm"))
        and 0 <= same["peak_point"] < 661,
        "invalid same-count comparison",
    )
    require(set(d["fixed"]) == {"g130", "g135"}, "missing fixed run")
    for case in d["fixed"].values():
        history(case)
    return d


def displacement(d):
    """Cross-check the full saved displacement history, independent of slip."""
    columns = [
        "max_node_fm",
        "normal_rms_fm",
        "tangent_rms_fm",
        "jump_rms_fm",
        "jump_ppb",
    ]
    require(
        d["start"] == 830
        and d["end"] == 4156
        and d["columns"] == columns
        and set(d["sides"]) == set(d["surface"]) == {"plus", "minus"},
        "different displacement protocol",
    )
    for side, group in d["sides"].items():
        require(set(group) == {"4", "5", "6"}, "missing quadrature")
        for case in group.values():
            rows, peaks = case["rows"], case["peaks"]
            require(
                len(rows) == 3327
                and all(
                    len(row) == 5
                    and all(type(x) is int and 0 <= x < 2**53 for x in row)
                    for row in rows
                ),
                "invalid displacement history",
            )
            # Each component and the vector norm were rounded up separately.
            for _, z, t, v, _ in rows:
                require(
                    max(z, t) <= v
                    and (v == 0 or (v - 1) ** 2 < z * z + t * t)
                    and v * v >= max(0, z - 1) ** 2 + max(0, t - 1) ** 2,
                    "inconsistent displacement norms",
                )
            for j, k in enumerate(columns):
                peak = max(range(len(rows)), key=lambda i: rows[i][j])
                require(
                    peaks[k] == [rows[peak][j], 830 + peak],
                    "incorrect displacement peak",
                )
        for metric in columns:
            coarse, mid, fine = [group[k]["peaks"][metric][0] for k in ("4", "5", "6")]
            require(
                fine < mid < coarse,
                f"displacement peak did not decrease {side} {metric}",
            )
    return d


def render():
    pack = {
        "displacement": displacement(evidence("displacement.json.gz")),
        "contact": contact(evidence("contact.json.gz")),
        "slope": slope(
            evidence("controls.json"), evidence("slope.json"), evidence("static.json")
        ),
    }
    pack["sectors"] = trial_sectors.local_map(
        evidence("sectors.json"), evidence("slip.json")
    )
    pack["progression"] = trial_sectors.progression(
        evidence("spatial.json"),
        evidence("slip.json"),
        pack["sectors"]["selected"],
        FILES["fixed-868.json"],
    )
    pack["proofs"] = []
    require(
        trial_corrections.audit(
            FILES["fixed-883.json"], end=883, history=pack["proofs"]
        )
        == 31200,
        "wrong correction count",
    )
    pack["continuous"] = continuous(
        evidence("fixed-883.json"), evidence("slip883.json"), pack["contact"], end=883
    )
    pack["reduction"] = reduction(
        evidence("pairs.json"), pack["slope"]["static"]["mesh"]
    )
    pack["incoming"] = incoming(evidence("feedback-877.json"), 876)
    pack["trial"] = trial_cycle.trial(
        evidence("diagnostic.json"), pack["incoming"], FILES["fixed-876.json"]
    )
    pack["shifted"] = {
        side: trial_cycle.shifted(
            evidence("shift-" + side + ".json"),
            side,
            pack["trial"],
            FILES["fixed-876.json"],
        )
        for side in ("plus", "minus")
    }
    pack["gravity"] = gravity(evidence("gravity.json"), pack["slope"]["static"]["mesh"])
    pack["bisected"] = bisected(
        evidence("bisected.json"),
        pack["gravity"][2]["paths"][0],
        pack["slope"]["static"]["mesh"],
    )
    pack["schedule"] = schedule(
        evidence("schedule.json"),
        pack["gravity"][2]["paths"][0],
        pack["bisected"]["refined"],
        pack["slope"]["static"]["mesh"],
    )
    pack["refined130"] = refinement130(
        evidence("refined130.json"),
        pack["schedule"]["paths"]["grid130"],
        pack["slope"]["static"]["mesh"],
    )
    pack["boundary"] = boundary(
        evidence("boundary.json"),
        pack["gravity"][2]["paths"][0],
        pack["slope"]["static"]["mesh"],
    )
    pack["studies"] = studies(
        evidence("studies.json"), pack["boundary"], pack["gravity"][2]["paths"][0]
    )
    pack["progress"] = refinement_checks(
        evidence("paths.json"), pack["studies"], pack["boundary"]
    )
    pack["local"] = trial_refinement.local(
        evidence("local.json"), pack["progress"], history
    )
    pack["bisection"] = trial_cycle.bisection(
        evidence("bisection.json"), pack["local"], history
    )
    pack["cycles"] = trial_cycle.cycles(evidence("cycles.json"))
    pack["mixed"] = trial_cycle.mixed(evidence("mixed.json"), pack["cycles"])
    turns = evidence("turns.json")
    combined = pack["bisection"]
    for k in ("baseA", "halfRedo"):
        require(turns["paths"][k] == combined["paths"][k], "different slope prefix")
    require(turns["mesh"] == combined["mesh"], "different mesh")
    for key in ("paths", "shared"):
        combined[key]["deep"] = turns[key]["deep"]
    trial_cycle.bisection(combined, pack["local"], history, extended=True)
    pack["fine"] = trial_cycle.fine_cycles(
        {"5" + side: evidence("fine-" + side + ".json") for side in ("plus", "minus")},
        pack["cycles"],
        pack["mixed"],
    )
    pack["response"] = trial_response.response(
        evidence("turning.json"),
        evidence("roots.json"),
        combined,
        evidence("after.json"),
    )
    end = pack["continuous"]["step"]
    chain = FILES[f"fixed-{end}.json"]
    pack["subdivided"] = {
        side: trial_response.subdivided(
            evidence(f"split883{side}.json"),
            evidence(f"whole-{side}.json"),
            pack["fine"]["5" + side],
            side,
            chain,
            end,
        )
        for side in ("plus", "minus")
    }
    pack["probes"] = {
        str(depth) + side: trial_response.probe_summary(
            evidence(f"probes{depth}-{side}.json"),
            depth,
            side,
            evidence(f"whole-{side}.json"),
            pack["fine"]["5" + side],
            evidence(f"fixed-{end}.json")["sides"][side]["record"],
        )
        for depth in (3, 4)
        for side in ("plus", "minus")
    }
    original = evidence(f"slip{end}.json")["sides"]["minus"]["p8"]["endpoints"]
    pack["p8Original"] = next(x for x in original if x["step"] == 864)["field"]
    pack["opening"] = trial_cycle.opening(
        {side: evidence("opening-" + side + ".json") for side in ("plus", "minus")},
        pack["fine"],
    )
    specific = {}
    for j in (879, 880, 881, 882, 883):
        proof = evidence(f"feedback-{j}.json")
        specific[str(j)] = incoming(proof, j - 1)
        fixed = evidence(f"fixed-{j}.json")
        require(
            all(
                item["target_only"]
                and item["method"] == "transported_jacobian"
                and len(item["checks"]) == j - 865
                and fixed["sides"][side]["transport"]["feedback"] == item
                for side, item in proof.items()
            ),
            "wrong destination",
        )
    pack["specific"] = specific
    pack["joint"] = {}
    for side in ("plus", "minus"):
        report = evidence(f"joint-{side}.json")
        require(
            report["side"] == side
            and report["before"] == specific["883"][side]
            and 0 < report["after"] < report["before"]
            and len(report["incoming"]) == 25
            and min(report["incoming"]) >= 0
            and [i for i, _, _ in report["steps"]] == list(range(846, 883))
            and all(a >= b >= 0 for _, a, b in report["steps"])
            and report["operators"] == proof[side]["operators"],
            "invalid joint bounds",
        )
        pack["joint"][side] = [report["before"], report["after"]]
    pack["revisit"] = {}
    for side in ("plus", "minus"):
        series = evidence(f"prefix-{side}.json")
        steps = series["steps"]
        require(
            series["side"] == side
            and series["prior"] == FILES["fixed-881.json"]
            and [t["step"] for t in steps] == list(range(865, 883))
            and all(
                0 < t["after"] <= t["before"]
                and len(t["incoming"]) == 25
                and min(t["incoming"]) >= 0
                for t in steps
            )
            and steps[-1]["before"] == specific["882"][side],
            "wrong revised prefix",
        )
        pack["revisit"][side] = [[t["step"], t["before"], t["after"]] for t in steps]
    pack["passed"] = trial_response.midpoint(
        evidence("passed.json"), combined["paths"]["baseA"]
    )
    pack["directional"] = trial_response.directional(
        {k: evidence(f"directional-{k}.json") for k in ("baseA", "deep")},
        combined["paths"],
    )
    pack["partition"] = trial_response.partitions(
        {k: evidence(f"local-{k}.json") for k in ("baseA", "deep")}, combined["paths"]
    )
    pack["micro"] = trial_response.perturbations(
        evidence("response.json"),
        evidence("halves.json"),
        evidence("roots.json"),
        evidence("turning.json"),
    )
    pack["closure"] = {}
    for side, row in evidence("fixed-881.json")["sides"].items():
        old = {"plus": 89704633, "minus": 89709440}[side]
        new = row["after"]["history_upper"]
        direct = row["load_bounds"]["direct_ppb"]
        rate = row["factor_ppb"]
        require(
            row["transport"]["feedback"]["centered"]
            and 0 < new < old
            and 0 < rate < direct,
            "wrong derivative bounds",
        )
        pack["closure"][side] = [old, new, direct, rate]
    trial = evidence("terminal-trial.json")
    require(
        trial["step"] == 880 and trial["prior"] == FILES["fixed-879.json"],
        "different shift",
    )
    pack["terminal"] = {}
    for side, item in evidence("fixed-880.json")["sides"].items():
        raw = trial["sides"][side]["original"]
        after = item["after"]
        require(
            raw >= 10**8 > after["upper"]
            and 0 < item["shift_upper"]
            and after["history_upper"] <= after["combined_history_shift_upper"],
            "missing recentering",
        )
        pack["terminal"][side] = [raw, after["upper"], item["shift_upper"]]
    transfer = evidence("feedback-878.json")
    pack["transfer"] = incoming(transfer, 877)
    checks = []
    for side, item in transfer.items():
        require(
            item["method"] == "transported_jacobian" and len(item["checks"]) == 13,
            "incomplete history",
        )
        for step, record in enumerate(item["checks"], 865):
            a, b = record["incoming"], record["baseline"]
            require(
                step == record["step"]
                and len(a) == len(b) == 25
                and all(
                    type(x) is int and 0 <= x <= y and y > 0
                    for x, y in zip(a, b, strict=True)
                ),
                "inconsistent history",
            )
            checks.append([step, side, max(x / y for x, y in zip(a, b, strict=True))])
    pack["guard"] = checks
    pack["normal"] = {
        side: trial_cycle.normal(
            evidence("normal-" + side + ".json"), side, pack["cycles"]["4" + side]
        )
        for side in ("plus", "minus")
    }
    pack["sources"] = trial_refinement.sources(
        evidence("sources.json"), evidence("spatial.json")["p8"]["source"]
    )
    pack["adaptive"] = trial_refinement.adaptive(
        evidence("adaptive.json"), FILES["fixed-876.json"], evidence("slip.json")
    )
    pack["additional"] = additional(evidence("fixed.json"), pack["slope"])
    pack["nested"] = nested(
        evidence("nested.json"), pack["additional"], pack["slope"]["static"]["mesh"]
    )
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf8")
    require(template.count("__EVIDENCE__") == 1, "invalid verification template")
    data = json.dumps(pack, separators=(",", ":"), allow_nan=False)
    return template.replace("__EVIDENCE__", data.replace("<", "\\u003c")).encode("utf8")
