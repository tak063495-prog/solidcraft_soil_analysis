"""Product label for generated pages and archived numeric trial releases."""

CURRENT = "1.0"


def label(version):
    if version == CURRENT:
        return "1.0"
    return "ベータ版 1" if version == "beta-1" else f"試用版 {version}"
