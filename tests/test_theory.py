"""The theory book: links, figures, sources, formulas and short examples.
All examples are run by ``python theory/check_examples.py``."""

import importlib.util
import re
from pathlib import Path

import pytest

BOOK = Path(__file__).parent.parent / "theory"
FILES = sorted(BOOK.glob("*.md"))


def _text(path):
    return path.read_text(encoding="utf-8")


def _prose(text):
    return re.sub(r"```.*?```", "", text, flags=re.S)


def test_the_book_is_complete():
    names = {p.name for p in FILES}
    listed = set(re.findall(r"\]\(([\w-]+\.md)\)", _text(BOOK / "README.md")))
    assert listed == names - {"README.md"}
    assert {f"{n:02d}" for n in range(1, 25)} <= {n[:2] for n in names}
    for p in FILES:
        if p.name[0].isdigit():
            for heading in ("## Summary", "## Exercises", "## Where this is used", "## Further reading"):
                assert heading in _text(p), f"{p.name}: {heading}"


def test_links_figures_and_numbers():
    used = set()
    for p in FILES:
        text = _text(p)
        for target in re.findall(r"\]\((?!https?:)([^)#\s]+)", text):
            assert (BOOK / target).exists(), f"{p.name}: {target}"
            used.add(target)
        tags = re.findall(r"\\tag\{([^}]+)\}", text)
        assert len(tags) == len(set(tags)), f"{p.name}: an equation number is used twice"
        number = p.name[:2]
        if number.isdigit():
            assert all(t.startswith(f"{int(number)}.") for t in tags), p.name
    figures = {f"figures/{p.name}" for p in (BOOK / "figures").glob("*.svg")}
    assert figures <= used, f"not used: {sorted(figures - used)}"


def test_references_to_equations():
    tags = {t for p in FILES for t in re.findall(r"\\tag\{([^}]+)\}", _text(p))}
    for p in FILES:
        for ref in re.findall(r"(?<![\w}])\(([1-9]\d?\.\d{1,2}[a-z]?)\)", _prose(_text(p))):
            assert ref in tags, f"{p.name}: equation ({ref}) does not exist"


def test_formulas_can_be_shown_on_github():
    for p in FILES:
        text = _text(p)
        assert "\\operatorname" not in text, p.name                          # not allowed there
        for formula in re.findall(r"(?<![\$\\])\$([^$\n]+)\$(?!\$)", _prose(text)):
            assert not re.search(r"\\[,;:!{}_]", formula), f"{p.name}: {formula}"


def test_citations():
    """Every citation is linked with its entry of the bibliography, every entry with the sections that cite it."""
    spec = importlib.util.spec_from_file_location("citations", BOOK / "citations.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert module.run() == []                             # otherwise: python theory/citations.py --write
    sources = module.bibliography()
    assert len(sources) > 170 and sources["pi-1997"] == ("Pi et al.", "1997") and sources["is-gps-200"] == ("IS-GPS-200", "")
    link = module._linker(sources)
    assert link("(Pi et al.,\n1997) and Pi et al. (1997), $x$ `Marini (1972)`") == (
        "([Pi et al.,\n1997][pi-1997]) and [Pi et al. (1997)][pi-1997], $x$ `Marini (1972)`")
    assert module.PLAIN.findall("Nobody and Noone (1999) and (Nobody, 2001)") == ["Nobody and Noone (1999)", "Nobody, 2001"]


def _translation():
    spec = importlib.util.spec_from_file_location("translation", BOOK / "translation.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_turkish_edition_is_complete_and_up_to_date():
    """Same programs, formulas, numbers, links and citations as the English chapters, and no English paragraph changed since the translation."""
    assert _translation().check() == []                   # otherwise: see the top of theory/translation.py
    figures = [{p.name for p in folder.glob("*.svg")} for folder in (BOOK / "figures", BOOK / "tr" / "figures")]
    assert figures[0] == figures[1]


def test_comparison_of_the_two_editions():
    t = _translation()
    english = "The height is wrong by 1.7 mm, see [chapter 9](09-troposphere.md#91-x) and $\\sigma$ ([Marini, 1972][marini-1972])."
    turkish = "Yükseklik 1.7 mm yanlıştır, bkz. [9. bölüm](09-troposphere.md#91-x) ve $\\sigma$ ([Marini, 1972][marini-1972])."
    assert t.differences(english, turkish) == []
    for wrong in (turkish.replace("1.7", "1,7"), turkish.replace("1.7", "1.8"), turkish.replace("\\sigma", "\\tau"), turkish.replace("[marini-1972]", "[niell-1996]"),
                  turkish.replace("09-", "10-"), english, "## " + turkish):
        assert t.differences(english, wrong) != [], wrong
    assert t.formula(r"x\ \text{if}\ y", {"if": "koşul:"}) == r"x\ \text{koşul:}\ y"
    assert t.slug("9.3 İyonosfer, `x` ve $\\mu$") == "93-i\u0307yonosfer-x-ve"


def _checker():
    spec = importlib.util.spec_from_file_location("check_examples", BOOK / "check_examples.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_comparison_of_outputs():
    same = _checker().same
    assert same("[ 0.    -0.     0.13 ] m", "[0.   0.   0.13] m")              # sign of a zero, other columns
    assert same("a 1.234 b 5e-3", "a 1.235 b 5e-3") and same("12\n", "12")
    assert not same("a 1.234", "a 1.237") and not same("a 12", "a 13")
    assert not same("a 1.2 3.4", "a 1.2") and not same("east 1.2", "west 1.2")


@pytest.mark.parametrize("chapter", ["04", "08", "17"])
def test_examples(chapter, monkeypatch, capsys):
    monkeypatch.chdir(BOOK.parent)
    module = _checker()
    path = next(p for p in FILES if p.name.startswith(chapter))
    assert module.check(path) == 0, capsys.readouterr().out
