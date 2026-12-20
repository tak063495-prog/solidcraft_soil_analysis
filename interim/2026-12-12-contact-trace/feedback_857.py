"""Apply a verified response to the incoming history before solving 857 through 884."""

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


# Independent SHA-256 pins for the incoming transport and feedback files.
PAIRS = {
    858: (
        "593ed5c98b4815ca9798681da8cd9a0bac46c3af5fcd4354ed78374a5a6f9363",
        "22113114d2562a24b1c2c53e31cf7415c9d3e078f1e6f585aa7f976735046ae7",
    ),
    859: (
        "a1fb8f19bb437b80fd0ecfb13eb98dd23f1f8c45da487bd56aec55e9978d8e83",
        "b3eb85137e180530ea781417e2539502f85431b4e7386c5efb487c6bad52db9f",
    ),
    860: (
        "f3ecf16f4adf0852fc3ef68e85d6fc6870af55d7a7d9493572d2e986782c9703",
        "3d985cc9964ac7b4d814c378bab6496477607ad50af2f8288d905100f8f9eabf",
    ),
    861: (
        "4bf5ae6360c8ba8c0e49bfd80383c4c3b6c377b18bc422bbce508202f63c62d0",
        "4d2b20b5659d5e76b95f1f4fd11f717b77723bef5c5625f86657054dbabb4071",
    ),
    862: (
        "7e6d213960225a7bc08b3c3339828d4f7a0e70270482a893f899b909231a1990",
        "7744135917c6ebe70a01f25fa8349a5b9719cfbd321e7a08c6d17bae2b98ccf5",
    ),
    863: (
        "0d36c7a400b35869e309aba15d4be48b72523d24c2ed59bea5f2fbaeab51ecff",
        "54de89ac4fcce489674e3e4266e72edb0e5c778d9c44fc7b7ca5ef2c4abdfa1a",
    ),
    864: (
        "bbe667d73b4d5bfe310b90821ba150fb5a9f3513c33c5c68d5eac020de0256f8",
        "0841e711c4241c9a0b46137c5e92bfed50b44a5e84a8ef7c6a1eace5a273864c",
    ),
    865: (
        "a5925f51c4f71ff4cde8cb5279f25ff2ebbf57a373866c60b93312066599eb53",
        "71190b8b50ab75b566169887d7a6bb0dbce362e6e81b5e58208aae7a195a3046",
    ),
    866: (
        "2c4b6f9a6f91b89a827738fbb2c569be013dd52b19f46bbe7c82f5930302fd10",
        "73a41714f5bd89de213ba7027293fd20ad041b3103f2bd55c973e5ee29d5bdd9",
    ),
    867: (
        "62d53ac7a7b6836dff0127bc3b98858d198aea013ec61dadac20f47eb6e09db4",
        "959321d4a80a96e4c493f1b369c6eb166d61d73fed4412c013f096a8cc2899e7",
    ),
    868: (
        "45d29167046a4985180467888ee6d751e31cc25bcc84a99625429bf7648437e4",
        "05c95faeb9756a7490d13cf4b6080b348a428867d61b3894ecd967886521ea27",
    ),
    869: (
        "0322a1a8c66b58c52340eb6afd02d6f6cd3838ef30d484579df1622e5c57463a",
        "98e8933941a935121e3efe3e7243eaf1f4b6c6c504c1ca2ea1c54e70df4e9e10",
    ),
    870: (
        "ccd0d93166d0b98b9aa776c38922a788620d7d130827813371543e1ea443de99",
        "66cc15aa80028d3ec4f711ae0f6b2a47739817ed757610c824e432fd599a1aab",
    ),
    871: (
        "826b87b344a59315bc014f58af6c0ee414eb8aca77d96a1600589414434690b5",
        "4117a8fca7cfeddfe8df176619c5e74bbd7598b9538346ece4363145d3fbbdbe",
    ),
    872: (
        "23766db78f38d83f906f202a491b630291c76f41ad9b390eca08041b534df39a",
        "02e9b2c974b47da4dbfb2c6acf5e49aeaba7c6ce7c84ccd6e1dd6ab4fa1bc417",
    ),
    873: (
        "b842886e73c06dfe8ab05cff349d40e4da5a168ddc7753dbce9287b6bda88f86",
        "9b4c1c8e03d43db969e88ec6b90bfc7dcf3a8e9bfd462227dbba9d57209de20c",
    ),
    874: (
        "2de2139a750f7f740b20c42219925647c6fca57749345ff46a705a4df4b63d19",
        "0cc41bba4ac9f28182cfe77439d338c73ae929e1cb56615491d6db19ca247757",
    ),
    875: (
        "f55f499ec43866bd6c46baa086f232cb413de7e9db90eee4608728dfedd60858",
        "c3806da9d1053944b4e938dc776033d7d3ca28cc1496d2624ac084a34b64baf0",
    ),
    876: (
        "f54cb1c0d97ef059a77064f15ffc613d92409112b33e64a84f4af5bdc279b78b",
        "8ccfee20605f91900d238e85e835432cb2d3bab24214e1f29674dfb77d60814e",
    ),
    877: (
        "65d3992043b65f90e071591cd1bac81f672e268d1c9b550bd717360ba5b9c61b",
        "ede6dce2dda794f18e27f8be33596cbc02c2571088a32fc952b9ab2bae741377",
    ),
    878: (
        "090c1df0227823fe885299fd3404aabc8c2841ac87497d48c541b8df34712217",
        "baa413cb8c64fb29d140d25eefc37418f20f45b4231bed8c30f2d31075334daa",
    ),
    879: (
        "35fd24b17e0a617a896f69158720d20e1144b12a80dd477b6df1ecc3b2bb2e4c",
        "0884bbee46bbe74aa59854c09dda0f19e215da9ebf3c54315139b16bda3fc49e",
    ),
    880: (
        "57a6875b1600784ee260f0f8e67d129a554106013c52c031521fc52b3e6ec4c2",
        "eaf66967f90271f3d57b4adbf324d9d14cfcbbb2709229cb72def7f2946431d6",
    ),
    881: (
        "3856defb0e127e381274e9e19fbfe4214cb87472df72788602d5092b75c0caec",
        "36c45e5509b5f34f6eecb4fca5754b9686a2333c5a6bafa555181522d607328d",
    ),
    882: (
        "fb5ab0ef82e54f7ab186be15fd1feaec2f151e96970f8bbfbf949b4cf831becb",
        "3ff929ae8aa5814afc9239cf4acd82bd84d042a1c436df94fc39e5dfcbb0c732",
    ),
    883: (
        "ebaecaa5453894be486f9144e1dbef6b3e276e61bce420c7bf2269ae8d1c417b",
        "8c1b5ad316f94658e6e64437dfd0ac3d3614129bc1b3f1798a3c08830c8e521b",
    ),
    884: (
        "9b9963356f1c3eb3d354a221e6ca97e1fc11bbae765ef181cad9374e9ff6b5ab",
        "f261dbb16c1b87bfae955dabe16f06353e24fe7a87b402011fae7bbc5c3bc522",
    ),
}


def records(step):
    if step == STEP:
        return PRE, PRE_HASH, db.REFINED_856_HASH, FILE, FILE_HASH
    if step not in PAIRS:
        raise ValueError("unsupported feedback step")
    transport, feedback = PAIRS[step]
    return (
        PRE.with_name(f"transport-{step}.json"),
        transport,
        db.fixed_prefix(step),
        FILE.with_name(f"feedback-{step}.json"),
        feedback,
    )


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
        if step >= 878:
            import numpy as np
            from chain_bounds import history_ratio

            require(len(proof["checks"]) == step - 865, "missing transport checks")
            for j, check in enumerate(proof["checks"], 865):
                base = history[j - 831]["sides"][side]["incoming"]
                fresh = check["incoming"]
                require(
                    check["step"] == j
                    and base == check["baseline"]
                    and len(fresh) == 25
                    and all(
                        type(a) is int and 0 <= a <= b
                        for a, b in zip(fresh, base, strict=True)
                    )
                    and check["upper"]
                    == history_ratio(np.asarray(fresh, object), scale),
                    "unverified earlier load",
                )
            require(
                [t["center"] for t in proof["terms"]]
                == [v["sides"][side]["load_bounds"]["center"] for v in history[15:]],
                "changed force centers",
            )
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
        choices=[STEP, *PAIRS],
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
