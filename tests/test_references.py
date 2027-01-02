"""Every publication that is cited anywhere is in docs/references.md, and
every module is listed there."""

import re
from pathlib import Path

ROOT = Path(__file__).parent.parent
DOI = re.compile(r"\b10\.\d{4,5}/[^\s\"'`|,;>\]]+")


def _dois(text):
    for a, b in (("%28", "("), ("%29", ")"), ("%3C", "<"), ("%3E", ">"), ("&lt;", "<"), ("&gt;", ">")):
        text = text.replace(a, b)
    out = set()
    for m in DOI.findall(text):
        while m.endswith((".", ":")) or (m.endswith(")") and m.count("(") < m.count(")")):
            m = m[:-1]
        out.add(m.lower())
    return out


def test_every_doi_is_in_the_bibliography():
    known = _dois((ROOT / "docs" / "references.md").read_text(encoding="utf-8"))
    assert len(known) > 80
    files = [*(ROOT / "src").rglob("*.py"), *(ROOT / "docs").rglob("*.md"), *(ROOT / "studies").rglob("*.md"),
             *(ROOT / "studies").rglob("*.py"), ROOT / "README.md"]
    missing = {}
    for f in files:
        for d in _dois(f.read_text(encoding="utf-8")):
            if d not in known and "zenodo.<record" not in d:
                missing.setdefault(d, []).append(f.name)
    assert not missing


def test_every_module_is_listed():
    text = (ROOT / "docs" / "references.md").read_text(encoding="utf-8")
    listed = set(re.findall(r"^\| `([\w.]+)` \|", text, flags=re.M))
    source = ROOT / "src" / "pygnsslab"
    # no methods of their own: helpers, interfaces and data tables of listed modules
    without = {"cli", "pipeline", "plot", "positioning.solution", "positioning.observables", "positioning.user_models", "extensions", "io.common", "download.http", "download.manager"}
    for f in source.rglob("*.py"):
        name = ".".join(f.relative_to(source).with_suffix("").parts)
        if f.name.startswith("_") or name in without:
            continue
        assert name in listed, f"{name} is missing in docs/references.md"
