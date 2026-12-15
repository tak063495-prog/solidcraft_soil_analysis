"""Product label for generated pages and archived numeric trial releases."""

CURRENT = "1.0.1"


def label(version):
    if version in ("1.0", CURRENT):
        return version
    return "ベータ版 1" if version == "beta-1" else f"試用版 {version}"
