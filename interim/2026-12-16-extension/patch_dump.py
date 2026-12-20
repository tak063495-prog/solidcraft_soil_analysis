"""Record complete patch results before the contact-box iteration."""

import hashlib
import json

import numpy as np
from branch_integral import integrate


def fingerprint(path, level, end, kwargs):
    h = hashlib.sha256()
    for item in (path, kwargs["indices"]):
        v = np.ascontiguousarray(item, dtype="<i8")
        h.update(str(v.shape).encode())
        h.update(v.tobytes())
    h.update(f"{level} {end} {kwargs.get('compare', False)}".encode())
    return h.hexdigest()


def record(exe, path, level, end, *, dest, **kw):
    result = integrate(exe, path, level, end, **kw)

    def convert(v):
        if isinstance(v, np.ndarray):
            return v.tolist()
        if isinstance(v, np.integer):
            return int(v)
        if hasattr(v, "denominator"):
            return {"num": v.numerator, "den": v.denominator}
        raise TypeError(type(v))

    with dest.with_suffix(f".depth-{level}.json").open(
        "x", encoding="utf8", newline="\n"
    ) as f:
        json.dump(
            {
                "inputs": fingerprint(path, level, end, kw),
                "result": result,
                "witness": kw.get("witness"),
            },
            f,
            default=convert,
        )
        f.write("\n")
    return result


def archive_depth(step):
    if step in (872, 873, 874, 879, 880, 881, 882, 883):
        return 14
    if step < 865 or step >= 869:
        return 15
    return 13 if step in (865, 866) else 14


# The fast replay checks both the archived bytes and the entire current
# integration input, including every corrected control and both face maps.
PINS = {
    (883, "plus", 9): "3b3dc95f952a3fbc9b7772a4586e17d9be63ef9d1b744d1a28df3866204938e2",
    (883, "plus", 14): "9c5fe57e8cb713020dd1f17bd2cc2fea1271f3d8a43331e0fafb2aa7d46d3d46",
    (883, "minus", 9): "6f34d5c59c4dde690ed63058ae4b2008f580aa0f3510db31be6c59835185c02c",
    (883, "minus", 14): "8e3110ce3885826410aab93bc38ce14ece0226cac5a5875fbc464b1d2fd0ec4b",
    (882, "plus", 9): "a54abf94a5834ef4efb5d463b2b64e6382d2b7188c55a19ffa2642f2bec1010c",
    (882, "plus", 14): "c9aa08984f197a2ed664eab29594a1f2371019faad69c57c794af248a10f7751",
    (882, "minus", 9): "cda25c74e3ba7f008ab2a53c13f711f7ded06334c3c6f1fb30e524dd7ab76664",
    (882, "minus", 14): "e9520c959ef680c88cf198be45c17d3b5a0b9b0a9a2c00dcedb56c275dbe44e6",
    (881, "plus", 9): "e2f3dc8aff6ed5bad49335435b492388c01fb0856946b276eb784065ff276cb7",
    (881, "plus", 14): "a11383fc1faff6729699676b3b0feb397085d98b6abc7a2225ad95c9fcac0c62",
    (881, "minus", 9): "208db03a44266736fff8d61fdf0d8ec2d6643e767c6a99928ff0acfce13b41ec",
    (881, "minus", 14): "cab1baf85c454b8485d019573c777d1b1040c7b3fcc9456004716d98f7690352",
    (880, "plus", 9): "c2c507097dbe98e6dc9a4e999e10d80fd77f06bb4d0333bb7a68a64830565cfc",
    (880, "plus", 14): "473583f0f4d03df0fb37956157ebb2a5287c29c44bfd05498f9e381a365f0a49",
    (880, "minus", 9): "aebbfc270096a120c51f4c090019369b57031a5c641727ce98b802d873f9d14f",
    (880, "minus", 14): "9f2854dc751769b18f1817046a4454f496fe1a9717a0ba0bfff6975eaaa44e72",
    (879, "plus", 9): "72b8ab1ebf8def78c2aeb7b80dd33f5400d21c0890ade74acc2737d4fc04a3bf",
    (879, "plus", 14): "832b8963efdeda0195eb190d13b2835638a4783306343bda30587388bb19b073",
    (879, "minus", 9): "b38ad3b5e0bfb468530ec61f0b32886fe0435638d116d581dcf38aa7cf15b300",
    (879, "minus", 14): "190b9b1cf8fef982b4e1027680e9bb0e6e413f1fa8609b6e2c2579ec1fcb798c",
    (878, "plus", 9): "019238c26d98fd59aa6d2cc5e1e09cba8008948807a129cc17f3083cb21c4c5d",
    (878, "plus", 15): "c38de8ec1f6c218660e5d1f7fce84ea8fc2b42df852557789f2986675d972d11",
    (878, "minus", 9): "7c18f0e68abf223ecd5a5e507a3bcce728d19aec2c5a1b50f04dbafe06aa6072",
    (878, "minus", 15): "9a6af8230be9cc299da4f7eb1e05fa314cb04d69827fae3e63391a7b43cec8b8",
    (877, "plus", 9): "d19fc6490612880a02faf49858dc3c4fc4061b49ca42d7c853e64d8930b575e9",
    (877, "plus", 15): "231f777cec1830b059c89e9e631624de48bb71ba48726bbf0417e9446105ffbc",
    (877, "minus", 9): "ebf90d065231bc4609c41555dff947c5081acca54f8958d3f5b48e3b802baeaa",
    (877, "minus", 15): "cee16b244515297768dd19a1bc954b2b0b5f037de2c44e53530af012d643ee21",
    (
        876,
        "plus",
        9,
    ): "9393556ed8bca2f1e62b88e2eb1cb22d07d48dff20e27d37f20e667c674b4f65",
    (
        876,
        "plus",
        15,
    ): "afba0bc79279e47c8e674b5340b31db66e24c905fae06cba693738a5c487175a",
    (
        876,
        "minus",
        9,
    ): "f2643e67a01ae1b2e3e7d0b221bd2dbcdf612836b0417bc348f98728d1b98236",
    (
        876,
        "minus",
        15,
    ): "fb50ae3c1fac5a8e78b814881bf4cbc8b8c8a3ca44e27ae3cbb0f5a186e987c6",
    (
        875,
        "plus",
        9,
    ): "c8204bc6c8ba680df6154db78d49ac5e361b2d288623df42d76b6065a662dd1a",
    (
        875,
        "plus",
        15,
    ): "ee5aa194a7af14396b06b5df8759b4dcb08a128f0af308b1691de17275aec3ef",
    (
        875,
        "minus",
        9,
    ): "c3edc055be95173a43507443de980c6794558bbf00347d578449685579f8218a",
    (
        875,
        "minus",
        15,
    ): "f64fc4fba7130ec4bd359877f3c84f47a37d08436eef8f64404a1f5b67d1c4b1",
    (
        874,
        "plus",
        9,
    ): "7c76aa4ba32986fb65b85e2f039a94331eacf97aec7862c073b75ba65742d8b1",
    (
        874,
        "plus",
        14,
    ): "9c632b5bfeafcb15cb2ab51fd40a126926856cf6c2b33d63d35990963df1cf9c",
    (
        874,
        "minus",
        9,
    ): "9296a80dc1c59cfdcb6b1d1b4d7e4446ee0fb4c385dd89bc4a7ebb371a1e42a4",
    (
        874,
        "minus",
        14,
    ): "80fd2f18b571b9b34e546d23f1d466d049dba5eafc93ea9e71d48641c0bb49c4",
    (
        873,
        "plus",
        9,
    ): "013b428f8557995045d3e5f78dfa4dd5cc5a6ca5bf3ef3967edd1364712ee16d",
    (
        873,
        "plus",
        14,
    ): "cad8452e0a2f87ba2b3ea3beaf280fec13bc88fa7ada41561ce7af2b583f6f11",
    (
        873,
        "minus",
        9,
    ): "7b177ec9bd2203926a61568f5e60d8008e2ee84bc2bd0498031e2ed7ba1d1b74",
    (
        873,
        "minus",
        14,
    ): "02534e96c3ea76fd2b96b55a9276cea2bd573dfb15e2fbe4fe53d37093d85863",
    (
        872,
        "plus",
        9,
    ): "01daa57d5a31b7ada3a4edb2df4c2b4ecf5a2e67342c22e7281b55612735a41c",
    (
        872,
        "plus",
        14,
    ): "d02d98eb1e4db3b682e3c65c6e1facd1b57d93c8de6f6ff474a73615c4e5eb2e",
    (
        872,
        "minus",
        9,
    ): "d430c4bd2efd9859ede9a0dd71ac55f26e8c1fddc2d5fc5a6d0d364457fdaa40",
    (
        872,
        "minus",
        14,
    ): "171ce09bfcfcdf1e63554d649a2d0393ab9a57a621ae4170cb975d32c649c1e4",
    (
        871,
        "plus",
        9,
    ): "25d560dee0de4cb55b1c308f7b6386078e6f8ce6f4c28ad06decfa437238cc84",
    (
        871,
        "plus",
        15,
    ): "dd7d7f882d6d674ea10695188c1e57cea5ac5aa0ce78950b569d3da2873a9376",
    (
        871,
        "minus",
        9,
    ): "8712c908c364211b9c19f2198f1c9c856c615a1a4fe54b7c6c32551eabf1bb06",
    (
        871,
        "minus",
        15,
    ): "d5d2db7a6c0162d55ddd1dd1694809630ae9f0de119d2bc25331ff2817d924dd",
    (
        870,
        "plus",
        9,
    ): "3e6724311bfb80c2f72b5caffd11f6a8120cbee6d0f33138fbe25d0a9c101414",
    (
        870,
        "plus",
        15,
    ): "cc0deece20e66527466cdd1d9f554263c40b79d6ca471447175e7616611c9947",
    (
        870,
        "minus",
        9,
    ): "400a536db017f4980f8e8278da05a47f6af7b60c03a00d63cbded161669ce909",
    (
        870,
        "minus",
        15,
    ): "b0a8baf8b34e4f0683bec9f537e0debb749812bd0e59421352040b0b9b53cfe1",
    (
        869,
        "plus",
        9,
    ): "8297cec84a481d9518623d41b6c38dc67d81ae9209d5a4b979c628346e7f6532",
    (
        869,
        "plus",
        15,
    ): "31fd0d9efd6a7ab23393dcd79a54e174387b50cd9a9f52a2fbd93e8bfb7fb444",
    (
        869,
        "minus",
        9,
    ): "ee956cde506ed4333dec89fc65e6232e649e753ec4c67d6815bb4c248bfa900c",
    (
        869,
        "minus",
        15,
    ): "bb87e4cb2214d0952898083d3deb61698dbf8986a61619fc4d8f0bde150c913e",
    (
        868,
        "plus",
        9,
    ): "63cab19306102b3b5e0d376b6f53bddd2e697e0e3ead187dd67c3477e0fcc296",
    (
        868,
        "plus",
        14,
    ): "05b07efe629e1dadb6e7b6d96f934ac334d368ed9a001d14981e219473ecf35d",
    (
        868,
        "minus",
        9,
    ): "1766d1f666c9cab106b9d773a43cc9a9a8ecbc897de8a468bfa27f2753883e6d",
    (
        868,
        "minus",
        14,
    ): "b168fb11eda6003d1a6f74efb2c2a9540fa75678c9a9e924ba9fabf741a8ebd9",
    (
        867,
        "plus",
        9,
    ): "845b540bf6a8ef423e8623f31fc5db20d351c2305c87cd5a7be9293c2a1907ba",
    (
        867,
        "plus",
        14,
    ): "a4c0c458f66f89af40e9cc0ccc2bd2a6cf6914ac5fbf1eeb6153f0799c243bf6",
    (
        867,
        "minus",
        9,
    ): "959d101552bca33b9a274cd05e1c018c1ec72f37f15a33f6bc416b4804fc3cad",
    (
        867,
        "minus",
        14,
    ): "61310bbd1ca8858286f1a9dff7fb0837c5a0cf206ab6900a338da8c6c9c8840a",
    (
        866,
        "plus",
        9,
    ): "066a437ff632628a015163558dfcf9f43978833e579aceb95f54c6b475993a76",
    (
        866,
        "plus",
        13,
    ): "d9d7aea3b8c7cbd2d443ed740c6734b9ecd2adcf609135cbfb040c37ff6b1158",
    (
        866,
        "minus",
        9,
    ): "591b45eaad3cdf558f7a7e6abe2313447b351e13b329f25d79a4022ca25499e5",
    (
        866,
        "minus",
        13,
    ): "24068c259fb88559e72155e23ccfdf08029c861d2eb84988266a6de6cebad1f5",
    (
        865,
        "plus",
        13,
    ): "406a827051f1001cb60139e9e78254251b1cd326cbd54c1fb3f23aa2d6522d54",
    (
        865,
        "minus",
        13,
    ): "8a2f01feb388c553b812dc5da11a3ad2f97dca542ab7e6fa01957ef5ad7dda1c",
    (
        865,
        "plus",
        9,
    ): "85fd98b10452f4da7a91477958c65252967651dd5ba6092115320788797e8c26",
    (
        865,
        "minus",
        9,
    ): "c2b07cd5e452bd213b2972eba69a39f45e89e0f73c0499503a94e7785f2307a1",
    (
        864,
        "plus",
        9,
    ): "c80fe5100e94450427c14f96bdb0ce8db68b5726c46479784e0041882f8dbba7",
    (
        864,
        "plus",
        15,
    ): "8ab5fb0ab7b34ae5aede8732698ebba4687cc01bf9a59b73433dd62cccce61db",
    (
        864,
        "minus",
        9,
    ): "365fbada4bc4c305939b4720863cdf6cdc17fef9e684860d503de8b549a91eee",
    (
        864,
        "minus",
        15,
    ): "93f6b10792e233e83ad96456ff5a7c208c8336e467f200d82ff3fb5bd2d5049e",
    (
        863,
        "plus",
        9,
    ): "709765e846557b39ea2217b5bd0a882cbbed279b94601c2499364b46a6793438",
    (
        863,
        "plus",
        15,
    ): "c7cd31292f1be77d5c071274cc9d465ab746b5e761023be2a44cf19a285e25d5",
    (
        863,
        "minus",
        9,
    ): "6f4c21dbf0a38eb7ebb20c61dfd9c43a698f946549d002814c504e47d71b1824",
    (
        863,
        "minus",
        15,
    ): "e5697a8231e6bb57990f5c2d18862bfea9cbe7faf8a4a646e2d4b423af7f2ae8",
    (
        862,
        "plus",
        9,
    ): "fa34bca8e5e033150fb44f9ee15f944315d97f0e810cbbf0cd529e27f8caf078",
    (
        862,
        "plus",
        15,
    ): "48958d2bcf0005b5085c27f6ccf1a1f8e842150845d5bb37104898cc649f5b00",
    (
        862,
        "minus",
        9,
    ): "0643554e7244ac1e91de8f177a26e19199e57e4636c0a5d81632383127188750",
    (
        862,
        "minus",
        15,
    ): "175aa4c896501b27d2556d0e0253f7be43549b92b0efead907251b30b7d92ba0",
}


def replay(exe, path, level, end, *, folder, step, side, **kw):
    from fractions import Fraction

    data = (folder / f"ep{step}{side}.depth-{level}.json").read_bytes()
    if hashlib.sha256(data).hexdigest() != PINS.get((step, side, level)):
        raise ValueError("unverified integration")

    def restore(obj):
        if set(obj) == {"num", "den"}:
            return Fraction(obj["num"], obj["den"])
        return obj

    stored = json.loads(data, object_hook=restore)
    fine = level != 9
    if (
        not kw.get("gram")
        or not kw.get("extended")
        or kw.get("compare", False) != fine
        or kw.get("depth", 4) != (5 if fine else 4)
        or kw.get("adaptive") is not None
        or stored["inputs"] != fingerprint(path, level, end, kw)
    ):
        raise ValueError("different patch input")
    raw, bounds = stored["result"]
    if fine:
        if kw.get("witness") != []:
            raise ValueError("missing quadrature witness")
        ((parts, scale),) = stored["witness"]
        kw["witness"].append(([(e, np.asarray(h, object)) for e, h in parts], scale))
    return [(n, e, np.asarray(x, object)) for n, e, x in raw], bounds
