"""Product label for generated pages and archived numeric trial releases."""

CURRENT = "beta-1"


def label(version):
    return "ベータ版 1" if version == CURRENT else f"試用版 {version}"
