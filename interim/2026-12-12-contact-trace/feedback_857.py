"""Apply a verified response to the incoming history before solving 857 through 874."""

import argparse
import json
from fractions import Fraction
from pathlib import Path

import chain_balance as c
import direction_balance as db
from refine_856 import envelope, require

STEP = 857
PRE = c.output(STEP).with_name("transport-857.json")
PRE_HASH = "e0a00d1b2d131c21b562936f45d4073b62220224a278fa4febcb75ee0bd33f4a"
FILE = PRE.with_name("feedback-857.json")
FILE_HASH = "671be2b87247f3a077c0e2d987b67aa0299627fe3e68ebb8754323f64e8a6b8a"


def records(step):
    if step == 857:
        return PRE, PRE_HASH, db.REFINED_856_HASH, FILE, FILE_HASH
    if step == 858:
        return (
            PRE.with_name("transport-858.json"),
            "593ed5c98b4815ca9798681da8cd9a0bac46c3af5fcd4354ed78374a5a6f9363",
            db.REFINED_857_HASH,
            FILE.with_name("feedback-858.json"),
            "22113114d2562a24b1c2c53e31cf7415c9d3e078f1e6f585aa7f976735046ae7",
        )
    if step == 859:
        return (
            PRE.with_name("transport-859.json"),
            "a1fb8f19bb437b80fd0ecfb13eb98dd23f1f8c45da487bd56aec55e9978d8e83",
            db.FIXED_858_HASH,
            FILE.with_name("feedback-859.json"),
            "b3eb85137e180530ea781417e2539502f85431b4e7386c5efb487c6bad52db9f",
        )
    if step == 860:
        return (
            PRE.with_name("transport-860.json"),
            "f3ecf16f4adf0852fc3ef68e85d6fc6870af55d7a7d9493572d2e986782c9703",
            db.FIXED_859_HASH,
            FILE.with_name("feedback-860.json"),
            "3d985cc9964ac7b4d814c378bab6496477607ad50af2f8288d905100f8f9eabf",
        )
    if step == 861:
        return (
            PRE.with_name("transport-861.json"),
            "4bf5ae6360c8ba8c0e49bfd80383c4c3b6c377b18bc422bbce508202f63c62d0",
            db.FIXED_860_HASH,
            FILE.with_name("feedback-861.json"),
            "4d2b20b5659d5e76b95f1f4fd11f717b77723bef5c5625f86657054dbabb4071",
        )
    if step == 862:
        return (
            PRE.with_name("transport-862.json"),
            "7e6d213960225a7bc08b3c3339828d4f7a0e70270482a893f899b909231a1990",
            db.FIXED_861_HASH,
            FILE.with_name("feedback-862.json"),
            "7744135917c6ebe70a01f25fa8349a5b9719cfbd321e7a08c6d17bae2b98ccf5",
        )
    if step == 863:
        return (
            PRE.with_name("transport-863.json"),
            "0d36c7a400b35869e309aba15d4be48b72523d24c2ed59bea5f2fbaeab51ecff",
            db.FIXED_862_HASH,
            FILE.with_name("feedback-863.json"),
            "54de89ac4fcce489674e3e4266e72edb0e5c778d9c44fc7b7ca5ef2c4abdfa1a",
        )
    if step == 864:
        return (
            PRE.with_name("transport-864.json"),
            "bbe667d73b4d5bfe310b90821ba150fb5a9f3513c33c5c68d5eac020de0256f8",
            db.FIXED_863_HASH,
            FILE.with_name("feedback-864.json"),
            "0841e711c4241c9a0b46137c5e92bfed50b44a5e84a8ef7c6a1eace5a273864c",
        )
    if step == 865:
        return (
            PRE.with_name("transport-865.json"),
            "a5925f51c4f71ff4cde8cb5279f25ff2ebbf57a373866c60b93312066599eb53",
            db.FIXED_864_HASH,
            FILE.with_name("feedback-865.json"),
            "71190b8b50ab75b566169887d7a6bb0dbce362e6e81b5e58208aae7a195a3046",
        )
    if step == 866:
        return (
            PRE.with_name("transport-866.json"),
            "2c4b6f9a6f91b89a827738fbb2c569be013dd52b19f46bbe7c82f5930302fd10",
            db.FIXED_865_HASH,
            FILE.with_name("feedback-866.json"),
            "73a41714f5bd89de213ba7027293fd20ad041b3103f2bd55c973e5ee29d5bdd9",
        )
    if step == 867:
        return (
            PRE.with_name("transport-867.json"),
            "62d53ac7a7b6836dff0127bc3b98858d198aea013ec61dadac20f47eb6e09db4",
            db.FIXED_866_HASH,
            FILE.with_name("feedback-867.json"),
            "959321d4a80a96e4c493f1b369c6eb166d61d73fed4412c013f096a8cc2899e7",
        )
    if step == 868:
        return (
            PRE.with_name("transport-868.json"),
            "45d29167046a4985180467888ee6d751e31cc25bcc84a99625429bf7648437e4",
            db.FIXED_867_HASH,
            FILE.with_name("feedback-868.json"),
            "05c95faeb9756a7490d13cf4b6080b348a428867d61b3894ecd967886521ea27",
        )
    if step == 869:
        return (
            PRE.with_name("transport-869.json"),
            "0322a1a8c66b58c52340eb6afd02d6f6cd3838ef30d484579df1622e5c57463a",
            db.FIXED_868_HASH,
            FILE.with_name("feedback-869.json"),
            "98e8933941a935121e3efe3e7243eaf1f4b6c6c504c1ca2ea1c54e70df4e9e10",
        )
    if step == 870:
        return (
            PRE.with_name("transport-870.json"),
            "ccd0d93166d0b98b9aa776c38922a788620d7d130827813371543e1ea443de99",
            db.FIXED_869_HASH,
            FILE.with_name("feedback-870.json"),
            "66cc15aa80028d3ec4f711ae0f6b2a47739817ed757610c824e432fd599a1aab",
        )
    if step == 871:
        return (
            PRE.with_name("transport-871.json"),
            "826b87b344a59315bc014f58af6c0ee414eb8aca77d96a1600589414434690b5",
            db.FIXED_870_HASH,
            FILE.with_name("feedback-871.json"),
            "4117a8fca7cfeddfe8df176619c5e74bbd7598b9538346ece4363145d3fbbdbe",
        )
    if step == 872:
        return (
            PRE.with_name("transport-872.json"),
            "23766db78f38d83f906f202a491b630291c76f41ad9b390eca08041b534df39a",
            db.FIXED_871_HASH,
            FILE.with_name("feedback-872.json"),
            "02e9b2c974b47da4dbfb2c6acf5e49aeaba7c6ce7c84ccd6e1dd6ab4fa1bc417",
        )
    if step == 873:
        return (
            PRE.with_name("transport-873.json"),
            "b842886e73c06dfe8ab05cff349d40e4da5a168ddc7753dbce9287b6bda88f86",
            db.FIXED_872_HASH,
            FILE.with_name("feedback-873.json"),
            "9b4c1c8e03d43db969e88ec6b90bfc7dcf3a8e9bfd462227dbba9d57209de20c",
        )
    if step == 874:
        return (
            PRE.with_name("transport-874.json"),
            "2de2139a750f7f740b20c42219925647c6fca57749345ff46a705a4df4b63d19",
            db.FIXED_873_HASH,
            FILE.with_name("feedback-874.json"),
            "0cc41bba4ac9f28182cfe77439d338c73ae929e1cb56615491d6db19ca247757",
        )
    raise ValueError("unsupported feedback step")


def verified(pre, step=STEP):
    *_, file, digest = records(step)
    require(c.digest(file) == digest, "different response data")
    return merge(pre, c.load(file), step)


def merge(pre, proofs, step=STEP):
    source, digest, prior, _, _ = records(step)
    require(
        c.digest(source) == digest
        and pre == c.load(source)
        and pre["step"] == step
        and pre["prior"] == prior,
        "different sector estimate",
    )
    require(set(proofs) == set(pre["sides"]) == {"plus", "minus"}, "missing direction")
    f, q = c.integers(c.geometry().load)
    scale = Fraction(f @ f, q * q)
    files = db.prior_files(step)
    history = [c.load(files.get(j, c.output(j))) for j in range(831, step)]
    sides = {}
    for side, proof in proofs.items():
        require(proof["side"] == side, "wrong side")
        original = pre["sides"][side]
        rows = [v["sides"][side]["outgoing"] for v in history]
        h = envelope(proof, original, rows, scale, step=step, head=pre["prior"])
        sides[side] = {
            **original,
            "feedback": proof,
            "sector_incoming": original["incoming"],
            "sector_history_upper": original["history_upper"],
            "incoming": proof["incoming"],
            "history_upper": h,
        }
    return sides


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--check", action="store_true")
    cli.add_argument(
        "--step",
        choices=range(857, 875),
        type=int,
        default=STEP,
    )
    args = cli.parse_args()
    source, _, _, file, _ = records(args.step)
    proofs = {
        s: json.loads((args.folder / f"fb{args.step}{s}.json").read_bytes())
        for s in ("plus", "minus")
    }
    sides = merge(c.load(source), proofs, args.step)
    if args.check:
        require(verified(c.load(source), args.step) == sides, "different response")
    else:
        with file.open("x", encoding="utf8", newline="\n") as stream:
            json.dump(proofs, stream, indent=2, sort_keys=True)
            stream.write("\n")
    print(c.digest(file))
    for side, item in sides.items():
        print(side, item["sector_history_upper"], item["history_upper"])
