"""Bundle the audited, read-only contact comparisons without the large raw solves."""

import hashlib
from pathlib import Path

INTERIM = Path(__file__).resolve().parents[1] / "interim"
OPENING = "2026-12-13-c01-substeps"
SLIP = "2026-12-12-contact-trace"
TEMPLATE = Path(__file__).with_suffix(".html")
# Keep both C-02 travel pages together: history.html links to index.html.
REPORTS = {
    "c01/partial-factors.html": (
        OPENING,
        "f26edd6aa77f00c7bcf5dfa158de03e958b1c22aafb6e02c387aad84c7b88aa9",
    ),
    "c01/partial-view.html": (
        OPENING,
        "af3b4a106438c8dad7608c80237527526c1d342e05530592879cfe28d6478401",
    ),
    "c01/opening-matrix.html": (
        OPENING,
        "32ad3c7cbcee3e604e729d401653242e30dc6565e29a2f2e7843f32118503012",
    ),
    "c01/recontact-points.html": (
        OPENING,
        "3202d3900d994f9db37abb6074d2e80d7ccae5761804863db372dc62b05324ee",
    ),
    "c01/shear-floor.html": (
        OPENING,
        "cfc0211b4176bc80d5adc1e6c1fa99db304f2d05749a3943eebe09b09f27bae7",
    ),
    "c02/face-balance.html": (
        SLIP + "/contact-travel",
        "8c112e23ba96052e3bfb42055c68f229428081d5028c18196e87069a90172339",
    ),
    "c02/chain-depth.html": (
        SLIP + "/contact-travel",
        "7b7d3ebd5771015ead4c04dd38e2f4c14751fbe79f57fe40b29178874e4e3e47",
    ),
    "c02/history-rules.html": (
        SLIP + "/contact-travel",
        "eab99723f72a2e7bc94fa7948854616af13fd66627358956a2c0e70b8d52ff21",
    ),
    "c02/onset.html": (
        SLIP + "/contact-travel",
        "20718573331a5a342564568681137306aa3898349d24aac2e06849f2aacf0b03",
    ),
    "c02/reload-quarter.html": (
        SLIP + "/contact-travel",
        "1edd8196d91b13d1c026c958199a999980e73ed1bf1d05cae95d1e90559cc1ee",
    ),
    "c02/reload-local.html": (
        SLIP + "/contact-travel",
        "6086a6e7c174ab14503bfa82eeb457146e66ee1ce7d9086396e0b7f9fe53ac6b",
    ),
    "c02/probe-view.html": (
        SLIP,
        "94776081342d3f5a80202090aed1bbe146e5949830bc9ecb983d02faa8e4a36c",
    ),
    "c02/shear.html": (
        SLIP + "/contact-travel",
        "d657386a113f6c49d05f67e65d3d78888a1826e3755346ca006f1694fcebbda0",
    ),
    "c02/reclosure.html": (
        SLIP + "/contact-travel",
        "15a157ed9cf60ef38ae3e6207383db5436d91c0d298ef81cf896069729930ea8",
    ),
    "c02/reversal.html": (
        SLIP + "/contact-travel",
        "814a4be478fde389f6e3190798c89089de9e25ce8cbf5e7b7d2f23cbc4b9c36f",
    ),
    "c02/reload.html": (
        SLIP + "/contact-travel",
        "c44de5d7f1737e34699c8ba4b5f2c2554df591cf1e18c33ea764bae0744615a6",
    ),
    "c02/history.html": (
        SLIP + "/contact-travel",
        "b539923b26b38cdad7003fa00ce0934b9aca280e1c09c0b2a8daefc8d0ccd625",
    ),
    "c02/index.html": (
        SLIP + "/contact-travel",
        "ea6b53bdc089e80d0a75a68cc7618ee93f362767ae11bb6511d5bde435017159",
    ),
}


# Require the original menu for each older distribution.
MENU_15 = "066682dad12ab5c6e9943021044aa50a4ec041b6bc2daca5c03896a75c854f40"
REPORTS_15 = (
    "c01/partial-factors.html",
    "c01/partial-view.html",
    "c01/opening-matrix.html",
    "c02/probe-view.html",
    "c02/history.html",
    "c02/index.html",
)


MENU_16 = "622e55020be365a7c04d587ef8244fc35943d4f3bc26971568df7777cef3224f"
REPORTS_16 = (
    "c01/partial-factors.html",
    "c01/partial-view.html",
    "c01/opening-matrix.html",
    "c01/recontact-points.html",
    "c02/probe-view.html",
    "c02/shear.html",
    "c02/reclosure.html",
    "c02/history.html",
    "c02/index.html",
)
MENU_17 = "dd6cc63e08437ec0efbd518cf1291b750e3b443a90dff4aea862ef3863b862f6"
REPORTS_17 = (
    *REPORTS_16[:-2],
    "c02/reversal.html",
    "c02/reload.html",
    *REPORTS_16[-2:],
)
MENU_18 = "09740eda41023ebef90c78af68e6796964e437aacc5f992fb13a7db0f8e69ddb"
MENU_19 = "fa11b00f6c9a2fc1d9800e805c176ebd0bf9979b8d90a5c9188dc6b5b2786543"
REPORTS_19 = (
    *REPORTS_17[:4],
    "c02/reload-quarter.html",
    "c02/reload-local.html",
    *REPORTS_17[4:],
)
MENU_191 = "277288ea63344794a780d5f95b199122ab581a4aecd958469a15b6316e4465ae"
REPORTS_191 = (*REPORTS_19[:4], "c02/onset.html", *REPORTS_19[4:])
MENU_110 = "81407f5f0ed23d0569db9bc1e2664f3f65895751ea58e40fcb29dd67478d0a35"
REPORTS_110 = (*REPORTS_191[:4], "c02/history-rules.html", *REPORTS_191[4:])
MENU_111 = "4289e1b89e977174c24e2ec5fe6ecdbda1ac4b902fca6c8a47aaa68360e362fa"
REPORTS_111 = (*REPORTS_110[:4], "c01/closed-loading.html", *REPORTS_110[4:])
MENU_112 = "921e5002ff27250aaef43874efa06c4d35739e1f68e74379098126d5edb054fc"
REPORTS_112 = (*REPORTS_110[:4], "c01/recontact-bridge.html", *REPORTS_110[4:])
MENU_113 = "056f6b7de5592e159482f75f88a56863a79e783923ca07ad1580b0dc66639fcc"
REPORTS_113 = (
    *REPORTS_110[:4],
    "c01/shear-floor.html",
    "c02/face-balance.html",
    *REPORTS_110[4:],
)
MENU_114 = "c2c5a5235caa07174db733e8b96e401715e0625d77e9a8a782a147ec659f7904"
REPORTS_114 = (*REPORTS_113[:6], "c02/chain-view.html", *REPORTS_113[6:])
MENU_115 = "0ce29a776d1db2483cbe6e8092af4077d14ab04f1ce627626575783b2a5e2bb9"
REPORTS_116 = (*REPORTS_113[:6], "c02/chain-range.html", *REPORTS_113[6:])
MENU_116 = "f51dcf205082a8d7ccb6dffd17a507d4b404d36f6443876d27af93bed370921d"
MENU_117 = "412ca1bd0b38bf1bc6b9341aa1649461117934e5bb9e200c5b188a9f8d7cf9b4"
MENU_118 = "2caf080218419418cdc4f80c88dbfb1e23c7d652308fdda07f57810d8ae8b7c1"
MENU_119 = "e8b01803bf9c0e898b72d59dd9dd5072b43402fedd9b9697d01e5ea6874ca3dd"
REPORTS_118 = (*REPORTS_113[:6], "c02/chain-resumed.html", *REPORTS_113[6:])
MENU_120 = "257a4d320df9dc27b56073ea1715fdb81b16cc1e9efc3b752fdcfa579007a279"
MENU_121 = "18d710b2fadb7c0a455f9f4ac2e6222fa656191067237d36022b7857c8fbc55e"
REPORTS_121 = (*REPORTS_113[:6], "c02/chain-detail.html", *REPORTS_113[6:])
MENU_122 = "8da9d38e513f31ce428161741fe5a5726702132db9863def050715b47b4d9b65"
MENU_123 = "8daa4895712f5229477ed69e04953d698f93b7d96867b952d61d56de91465691"
REPORTS_124 = (*REPORTS_113[:6], "c02/chain-gram.html", *REPORTS_113[6:])
MENU_124 = "112119b47abe5b2727833691feb7b344539f9defcc46469c2ea01c7fedb770dd"
MENU_125 = "cc73b38966968d115e775907105970e2f187970bf50f9b4f9f8968552dbc0189"
MENU_BETA = "4c94446d17d09c95522765751fbf6be07697b056d8f52c46e6734850a0b899a9"
MENU_RELEASE_1 = "20df39902789ed7cfaf1fa59e545b2c10607fba96db13f497fb447bafa1f12cc"
MENU_126 = "801f36d40b6c70a8904e69d9597e87bbaa60dc0e14efa9903649059e65cf6d60"
REPORTS_126 = (*REPORTS_113[:6], "c02/chain-depth.html", *REPORTS_113[6:])

ARCHIVED = {
    "c02/chain-gram.html": (
        SLIP + "/contact-travel",
        "a6afed900be3b3b3394a8f17766c0c189097938a3eecf8b761fb334537deeef6",
    ),
    "c02/chain-detail.html": (
        SLIP + "/contact-travel",
        "4960978b85ba3e5d607edeb272f081b170560d8eabeff4af3d9687394f6f8b0f",
    ),
    "c02/chain-resumed.html": (
        SLIP + "/contact-travel",
        "3c9933fc9bc25c286c42aceea93eeb49b12afa1d9f551d72e33e47238c6ef776",
    ),
    "c02/chain-range.html": (
        SLIP + "/contact-travel",
        "08aa0c52dce7177f0f24c860ddc3d8b417df8e1b14a207c6e366d4bf8bdc74f8",
    ),
    "c02/chain-view.html": (
        SLIP + "/contact-travel",
        "bac8b55b4a51104f01a7a6801e740761eccba1a5a2122a734a5f1a898f149f4c",
    ),
    "c01/recontact-bridge.html": (
        OPENING,
        "40f4d6a284dbd2ac4e037b27e58f5344396234e293806db7b5f3f1184cfdf24b",
    ),
    "c01/closed-loading.html": (
        OPENING,
        "4cc90563110e292a50e91bbabc1441bab0acc96c105f70d0083d39fbe7f3533e",
    ),
}
LEGACY = {
    "1.5": (MENU_15, REPORTS_15),
    "1.6": (MENU_16, REPORTS_16),
    "1.7": (MENU_17, REPORTS_17),
    "1.8": (MENU_18, REPORTS_17),
    "1.9": (MENU_19, REPORTS_19),
    "1.9.1": (MENU_191, REPORTS_191),
    "1.10": (MENU_110, REPORTS_110),
    "1.11": (MENU_111, REPORTS_111),
    "1.12": (MENU_112, REPORTS_112),
    "1.13": (MENU_113, REPORTS_113),
    "1.14": (MENU_114, REPORTS_114),
    "1.15": (MENU_115, REPORTS_114),
    "1.16": (MENU_116, REPORTS_116),
    "1.17": (MENU_117, REPORTS_116),
    "1.18": (MENU_118, REPORTS_118),
    "1.19": (MENU_119, REPORTS_118),
    "1.20": (MENU_120, REPORTS_118),
    "1.21": (MENU_121, REPORTS_121),
    "1.22": (MENU_122, REPORTS_121),
    "1.23": (MENU_123, REPORTS_121),
    "1.24": (MENU_124, REPORTS_124),
    "1.25": (MENU_125, REPORTS_124),
    "1.26": (MENU_126, REPORTS_126),
    "beta-1": (MENU_BETA, REPORTS_126),
    "1.0": (MENU_RELEASE_1, REPORTS_126),
}


def link_onset(raw):
    """Bring the reload note up to date only in bundles containing onset.html."""
    prior = "初期せん断では正側 92 件、負側 90 件が判定保留です。".encode()
    if raw.count(prior) != 1:
        raise ValueError("unexpected reload note")
    current = (
        '初期せん断の保留分は<a href="onset.html">追加検査</a>で判定しました。'
        "滑り場の差が 0.1% を超えたのは正側 7 件、負側 10 件です。"
    )
    return raw.replace(prior, current.encode())


def contents(source=INTERIM, *, legacy_menu=None, version="1.5"):
    if legacy_menu is None:
        home = TEMPLATE.read_bytes().replace(b"\r\n", b"\n")
        reports = REPORTS
    else:
        expected, reports = LEGACY[version]
        if hashlib.sha256(legacy_menu).hexdigest() != expected:
            raise ValueError(f"wrong {version} contact menu")
        home = legacy_menu
    data = {"index.html": home}
    sources = {**ARCHIVED, **REPORTS}
    for name in reports:
        folder, expected = sources[name]
        if home.count(f'href="{name}"'.encode()) != 1:
            raise ValueError("wrong contact navigation: " + name)
        raw = (source / folder / Path(name).name).read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(raw).hexdigest() != expected:
            raise ValueError("contact comparison changed: " + name)
        if name == "c02/reload-quarter.html" and "c02/onset.html" in reports:
            raw = link_onset(raw)
        data[name] = raw
    return data


def include(target):
    data = contents()
    target.mkdir()
    for name, raw in data.items():
        path = target / name
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as stream:
            stream.write(raw)
