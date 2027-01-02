"""The description of the package for PyPI.  Everything else is in ``pyproject.toml``.

It is README.md, with links that also work outside of GitHub: the relative ones lead to the files of this version.
"""

import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPOSITORY = "PyGnssLab/pygnsslab"


def version() -> str:
    return re.search(r'(?m)^version = "(.+)"', (HERE / "pyproject.toml").read_text(encoding="utf-8"))[1]


def description(text: str, tag: str) -> str:
    """README with full addresses; program code stays as it is."""

    def address(link: str, image: bool) -> str:
        if re.match(r"[a-z]+:", link):
            return link
        if link.startswith("#"):                                    # PyPI gives headings no address
            link = "README.md" + link
        if image:
            return f"https://raw.githubusercontent.com/{REPOSITORY}/{tag}/{link}"
        return f"https://github.com/{REPOSITORY}/{'tree' if link.endswith('/') else 'blob'}/{tag}/{link}"

    def links(part: str) -> str:
        # image, its address; a link around an image keeps its own
        part = re.sub(r"(!\[[^\]]*\]\()([^)\s]+)", lambda m: m[1] + address(m[2], True), part)
        part = re.sub(r"(?<!!)(\[(?:[^\[\]]|!?\[[^\]]*\](?:\([^)]*\))?)*\]\()([^)\s]+)", lambda m: m[1] + address(m[2], False), part)
        return re.sub(r'\b(src|srcset)="([^"]+)"', lambda m: f'{m[1]}="{address(m[2], True)}"', part)

    return "".join(part if k % 2 else links(part) for k, part in enumerate(re.split(r"(?ms)(^```.*?^```$)", text)))


if __name__ == "__main__":
    from setuptools import setup                                    # only to build: the test of this file does without it

    setup(
        long_description=description((HERE / "README.md").read_text(encoding="utf-8"), f"v{version()}"),
        long_description_content_type="text/markdown",
    )
