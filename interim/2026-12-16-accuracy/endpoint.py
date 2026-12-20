"""Certify a post-857 endpoint, without updating its prescribed correction."""

import argparse
import hashlib
import json
import sys
import time
from fractions import Fraction
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-convergence"))
sys.path.insert(0, str(HERE.parent / "2026-12-12-contact-trace"))

import branch_integral
import chain_balance as c
import direction_balance as db
import fast_chain
import patch_response
import project_center
from jump_bounds import paired_response
from slip_chain import controls
from slip_space import chain_to
from transport_response import endpoint_operator

sys.path.insert(0, str(HERE.parent / "2026-12-16-extension"))
import kernel as extended_kernel
from patch_dump import archive_depth, record, replay

FIELDS = {
    (884, "plus"): "9f24abe4df24117a6a3e8b1231ed25d9b95e6e38cd4f76838852b3041017d7e2",
    (884, "minus"): "94266bdb3440890ff0aaade417509b184d9fd5337457faa388275ddfb21b8fb7",
    (883, "plus"): "cafef13c3af91d6553ca2ed3ba134d7baaa35b0c7c42562bf6e400e531320024",
    (883, "minus"): "47c2573aaac5af2bf72499da446d534d2299e506dced2a106b7c3e515e9fcd11",
    (881, "plus"): "07ee323a2c79ba509673461ab9905a8b625c06c1f0119dff4013dcd079dee09c",
    (882, "plus"): "882ad466a530ee7549f5b71ea6c0bcefacffa608b1eb22ca01cebfefaae1b935",
    (881, "minus"): "a32398d236d5e1de761a4ae84e87a570b661feb74239632acf04421ae62effcb",
    (882, "minus"): "1d506fcc9710feb5ef2595bdadd745ab91f16b953381adc5459c0727e7d81272",
    (879, "plus"): "54654a1eb22cf3b1b8cb960b5709ced6e76a75b307f4dc7f58aa8b2dc278d9fa",
    (880, "plus"): "857f8eb00ec0512abd05e57c9d566e72c458b2fc07c42f2898852837a3d3daf9",
    (879, "minus"): "29846439126705b8a1560f41dbac962db487afcf52f61127aae7b89a6e6c9f8e",
    (880, "minus"): "35574405f0cc03886d983302c64cdf654f56edad4f4a583fdcc2630d7f2068da",
    (878, "plus"): "02d77a80468ff0764dfec1c454e7993fdacb2db0545d158dcb6c9ec9ea9dd7d5",
    (878, "minus"): "bcf9bdb0d4c8e37605772c36c9ac59f451cd3e162251e6243cba94f359c057d1",
    (877, "plus"): "ced2908dec01eebbc5952445c7705d0bbf693ddb6f7cfd0ec2c9498ae3a5b710",
    (877, "minus"): "f9d08df96b20b15d57036f3f5e1069d0b86b0d912e3ba1f5f9d4905aaf3af48e",
    (876, "plus"): "b391468f97228a5b2575c1726f387f81ee4984952bc9d3795c59efb125338cb9",
    (876, "minus"): "8ef0e7645043443e3d8ae24575063948fd44d5e35a7b0e99a6e0c1b35b588d0a",
    (875, "plus"): "d751ce01c7c6f238b5d1c846caed1c38986c0db929eda87c0819fa7458f24b5f",
    (875, "minus"): "3da6503cde79b99a728401dca15c464033178c2fcb6d1ae9416226467c5ff2ba",
    (874, "plus"): "024cee1bafbd09a8c341448515d0d3ce1d943bd38adce764024c1a7a29226d8a",
    (874, "minus"): "ebe9c3698e62907c2631f007663e84bcc798d2ee683cb088078b0d9c35aeeb60",
    (873, "plus"): "3bfb5183b8695966df1f3e8df51f3ab4dc6ca71a431e073bedefe97dfd99639f",
    (873, "minus"): "6dee08f4bea8bab5695eb7631bd067f7cb376fda20eb66c953c52b4e8991673c",
    (872, "plus"): "3413bc5c102a190ddbc59c7eda102607112af370c668b885b16f77a35ba2a134",
    (872, "minus"): "878c1b9fc94b5484193f0e4b49253355104587be6fc0dc3fdb7e6acf994cedc7",
    (871, "plus"): "1507802ba9fca63bc8309dc72f74ff55811df1a885b1e6d8a9847f993c7e2855",
    (871, "minus"): "3a267ee51e6316097a8ab81f1c58648d77281f665db426bca7b026fe2f60899f",
    (870, "plus"): "836f38d118c9c05567df20824aa0837f183d3e975f2e8faa009d595da3bb6b3b",
    (870, "minus"): "cc6de51d7ef582c00ceb7ea71f46860812b6dc2a07ce216d33f9c68e3b9f5431",
    (869, "plus"): "c55d48a4edfce00dd25cef6f735b8afed043c5eeb1e813bee069fbc2bc290097",
    (869, "minus"): "1479c266d12743fab9f153ea1db2a5271c68d62f2e94a203bb8eac76cb30b030",
    (868, "plus"): "b3c7b7e9834bf12ccdab4c6dc083dfcd9b3d74a4e943269694e86800430571fe",
    (868, "minus"): "e6152e7156f5eedf48eeb3b51faa8a0d55febb503588354923563b4f70dbeab9",
    (867, "plus"): "41bb8ed12d522b999aaebfc6367a40c80a453b5b97b8843aff8ae9461bc6e236",
    (867, "minus"): "5b2e3a77d7314e033c869000e8e2c30086f6caa2eb023299c20d365425cf891a",
    (866, "plus"): "81bd626110be2d26c76c7a82998dd3f53afc60ff69f765bff6fe11e7e1e5b5e2",
    (866, "minus"): "928b6e9181ef65b691ababed7cab247c6be4d5528e3847310bd4f657617715a0",
    (865, "plus"): "d912a2c270f3eaea249e0a98d10007f69c9e11c65317679077cd9daf828e81d0",
    (865, "minus"): "bbee2a72231bda28fc4b42ecc9aab465441e700ec2df32ca03ad76bef4f09c38",
    (864, "plus"): "d55dce36908c5485ba08905a097dba4809c6544b3557a9a5c986ad3d6860ea48",
    (864, "minus"): "17f436d6d9ecb23c315b59b5c16b0796033c24b378d2a69cf7773695ba21b0eb",
    (863, "plus"): "2259267665f3f30415261326d8657842d17879bd7817b824d36f10813292f2a9",
    (863, "minus"): "f01f81491225a2d125157218a48f2484eddbc070854adc1ae504f8989cfad595",
    (862, "plus"): "4c9b6d8b7c5c5867ac84fbcf8bb8d66b06af33159d304a99cb7533d0690cef64",
    (862, "minus"): "e11f1d72ebcbc55aaafc470cec11ec84eeb4c04caf909fa3c1d226cd5a0505b9",
    (858, "plus"): "49f9d3a09a2578f26400da97ce3d78334615f17da66798754e6ec67edb953881",
    (858, "minus"): "e9041af9fe9acacf3dda90e6df21262e5dda9641052df4ae03149fec169e649d",
    (859, "plus"): "3b2d6ddf7c46703db11e261c43a73fc42d19955288338c3fccee25abe06739c4",
    (859, "minus"): "a9cf560bf1144a4169679c76bad951556e99c5873ad122b17b77780dd3461b37",
    (860, "plus"): "da8869cc35dbc5845a333273ce1bb5e7bf39ea8617d9e21126669ce0cd28fbe6",
    (860, "minus"): "53e60c036745f3a499b3ae8ac05e351f97281789cf4a1468119597417bcb6822",
    (861, "plus"): "d1378086918e9ffff13881d8277f9a617cd2475416062a2e4317f10912f5b66e",
    (861, "minus"): "cff0c21ce0cf9a42d04f0875e5b7bfadef5faa70d4a33baede90c7f25493b26f",
}


STEPS = sorted({j for j, _ in FIELDS})


def candidate_field(path, step, side):
    if (step, side) not in FIELDS:
        raise ValueError("unverified candidate")
    with np.load(path, allow_pickle=False) as data:
        u = data["u"][step - 858]
    fingerprint = hashlib.sha256(np.ascontiguousarray(u, dtype="<f8")).hexdigest()
    if u.shape != (750,) or fingerprint != FIELDS[step, side]:
        raise ValueError("different displacement field")
    return u, fingerprint


def run(
    base,
    path,
    side,
    stop,
    workers,
    depth,
    step=858,
    moments=None,
    *,
    archived_transport=False,
):
    begin = time.monotonic()
    u, fingerprint = candidate_field(path, step, side)
    g = c.geometry()
    layout = c.sources(g, side)[3:6]
    history, head = chain_to(step - 1)
    if head != db.fixed_prefix(step):
        raise ValueError("different prefix")
    entry = []
    key, support, total, raw, prior_blocks, v = c.start(
        g, side, base, step, history, layout, entry=entry
    )
    if moments is None and not archived_transport:
        transfer = db.checked_transport(base, step, head)
    else:
        from feedback_857 import records, verified

        previous = c.load(records(step)[0])
        if previous["prior"] != head:
            raise ValueError("different history for patch replay")
        transfer = verified(previous, step)
    extended = step >= 862
    cert = transfer[side]["direction"] if extended else db.certificate(step)[side]
    if (transfer[side] if extended else cert)["record"] != key:
        raise ValueError("different record")
    incoming = db.apply_transport(transfer, side, db.attenuate(total, cert["rate_ppb"]))
    free = np.isnan(g.constraint)
    np.testing.assert_array_equal(u[~free], v[~free])
    ticks = np.rint((u[free] - v[free]) * c.ATTO).astype(np.int64).tolist()
    candidate, _ = c.move(v, free, ticks)
    diff = float(np.max(abs(candidate - u)))
    print(
        side,
        "starting",
        max(map(abs, ticks)),
        diff,
        round(time.monotonic() - begin, 1),
        flush=True,
    )
    response = c.Response(*c.compliance(g, layout))
    operator = partial(
        endpoint_operator,
        blocks=entry + raw + [controls(v, layout)],
        ix=layout[2],
        step=step,
    )
    box = partial(
        patch_response.enclosure,
        paired=paired_response(g, layout, response.verified),
        area_operator=operator,
    )

    def progress(level, n, rows):
        print(
            side,
            level,
            len(rows),
            n,
            sum(r[0] for r in rows),
            round(time.monotonic() - begin, 1),
            flush=True,
        )

    coverage = {858: Fraction(2, 3), 859: Fraction(4, 5)}.get(step, Fraction(19, 20))
    if step == 861 and depth == 14:
        coverage = Fraction(1, 4)
    archived_depth = archive_depth(step)
    selective = depth < 15 and step < 865
    with TemporaryDirectory() as folder:
        build = extended_kernel.build if extended else fast_chain.build_fast
        exe, executor = build(Path(folder))
        integrator = branch_integral.integrate
        if moments is not None:
            if not extended or depth != archived_depth:
                raise ValueError(
                    f"archived integration requires depth {archived_depth}"
                )
            integrator = partial(replay, folder=moments, step=step, side=side)
        elif extended and depth == archived_depth:
            integrator = partial(record, dest=stop)
        row = c.solve(
            g,
            c.integers(g.k),
            layout,
            response,
            exe,
            stop,
            (key, support, incoming, raw, prior_blocks, v),
            (9, 9, depth),
            fixed_ticks=ticks,
            contact_box=box,
            patch_loads=True,
            separate_loads=True,
            gram_loads=True,
            fine_projection=True,
            mixed_force=True,
            refine_unresolved=selective,
            center_bound=project_center.projected,
            integrator=partial(
                integrator,
                workers=workers,
                stop=stop,
                progress=progress,
                coverage=coverage,
                extended=extended,
            ),
        )
    if 859 <= step and selective:
        row["selection_coverage"] = [coverage.numerator, coverage.denominator]
    db.accumulate(row, total, incoming)
    row["transport"] = transfer[side]
    print(side, row["after"], row["factor_ppb"], flush=True)
    return {
        "step": step,
        "source": extended_kernel.EXECUTOR if extended else fast_chain.REFERENCE,
        "executor": executor,
        "prior": head,
        "direction": db.direction_for(step),
        "elastic": c.STRESS,
        "weight_depth": c.WEIGHT_DEPTH,
        "units": c.ATTO,
        "angular": db.ANGULAR,
        "input_sha256": fingerprint,
        "roundoff_m": diff,
        "side": side,
        "sides": {side: row},
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("base", type=Path)
    cli.add_argument("data", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument(
        "--step",
        type=int,
        choices=STEPS,
        default=858,
    )
    cli.add_argument("--depth", type=int, choices=(12, 13, 14, 15), default=13)
    cli.add_argument("--workers", type=int, choices=range(1, 9), default=6)
    cli.add_argument(
        "--moments", type=Path, help="verify and replay archived quadrature"
    )
    cli.add_argument(
        "--archived-transport",
        action="store_true",
        help="verify the pinned transport and feedback while recomputing quadrature",
    )
    a = cli.parse_args()
    if a.out.exists():
        cli.error("choose a fresh output")
    d = run(
        a.base,
        a.data / ("surface-" + a.side + ".npz"),
        a.side,
        a.out.with_suffix(".stop"),
        a.workers,
        a.depth,
        a.step,
        a.moments,
        archived_transport=a.archived_transport,
    )
    with a.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(d, f, allow_nan=False, indent=2)
        f.write("\n")
    if d["sides"][a.side]["after"]["status"] != "below":
        raise SystemExit("unresolved contact force")
