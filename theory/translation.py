"""The Turkish edition of the theory book (theory/tr).

    python theory/translation.py                      check: is every chapter translated and up to date?
    python theory/translation.py export DIR           write what has to be translated to DIR/<chapter>.en.md
    python theory/translation.py verify DIR 07        compare the translation of these chapters with the English text, without writing
    python theory/translation.py build DIR            put DIR/<chapter>*.tr.md together with formulas, programs and links
    python theory/translation.py build DIR --partial  the same with chapters that are not complete

Only the prose is translated.  Programs, their output, formulas, numbers, links and citations are taken from the
English chapter, so the two editions cannot contradict each other.  A chapter is a list of units (paragraph, heading,
list, table) separated by blank lines.  ``theory/tr/sources.json`` holds a fingerprint of the English text of every unit: when an
English paragraph changes, the check names it, and ``export`` writes only the changed ones.

Files for translators contain the units with their numbers (``%% 12``).  A file ``.tr.md`` repeats the number and gives the Turkish
text.  Units marked BLOCK are left out.  The rules and the list of terms are in ``theory/tr/ceviri-kurallari.md``.
"""

import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

BOOK = Path(__file__).parent
TURKISH = BOOK / "tr"
SOURCES = TURKISH / "sources.json"
FORMULA_TEXTS = TURKISH / "formula-texts.json"
RULES = "ceviri-kurallari.md"
LIST = "appendix-e-bibliography.md"
DEFINITION = re.compile(r"^\[[a-z0-9-]+\]: ")
ENTRY = re.compile(r'^\* <a id="([a-z0-9-]+)"></a>')
MATH = re.compile(r"(?<![\\$])\$(?!\s)((?:[^$\\]|\\.)+?)(?<!\s)\$(?!\d)", flags=re.S)
LINK = re.compile(r"(!?)\[((?:[^\[\]]|\[[^\]]*\])*)\]\(([^)\s]+)\)")
CITATION = re.compile(r"\[([^\[\]]+)\]\[([a-z0-9-]+)\]")
NUMBER = re.compile(r"\d+(?:\.\d+)*")


# ---------------------------------------------------------------------------
# units
# ---------------------------------------------------------------------------

def units(text):
    """``[(kind, text)]`` of a chapter: ``block`` (between fences) or ``prose``; definitions of links are left out."""
    out, lines, fence = [], [], False

    def close(kind):
        if lines:
            out.append((kind, "\n".join(lines)))
            lines.clear()

    for line in text.split("\n"):
        if line.lstrip().startswith("```"):
            if not fence:
                close("prose")
            lines.append(line)
            if fence:
                close("block")
            fence = not fence
        elif fence:
            lines.append(line)
        elif not line.strip():
            close("prose")
        elif not DEFINITION.match(line):
            lines.append(line)
    close("prose")
    return out


def separators(text):
    """Whether a blank line precedes each unit (a formula can follow the text directly)."""
    out, position = [], 0
    for _, unit in units(text):
        i = text.index(unit, position)
        out.append(i < 2 or text[i - 2:i] == "\n\n")
        position = i + len(unit)
    return out


def fingerprint(unit):
    return hashlib.sha256(re.sub(r"\s+", " ", unit).encode()).hexdigest()[:12]


def slug(heading):
    """Address of a heading, the same on GitHub and on the website."""
    heading = re.sub(r"\$[^$]*\$", "", heading)
    return re.sub(r"[^\w\u0300-\u036f\s-]", "", re.sub(r"[`*]", "", heading).lower()).strip().replace(" ", "-")


def headings(text):
    return [u.lstrip("#").strip() for kind, u in units(text) if kind == "prose" and re.match(r"#+ ", u)]


# ---------------------------------------------------------------------------
# what both languages have in common
# ---------------------------------------------------------------------------

def formula(text, texts):
    """Formula with its words in Turkish."""
    return re.sub(r"\\text\{([^{}]*)\}", lambda m: "\\text{" + texts.get(m[1], m[1]) + "}", text)


def words_of_formulas(text):
    return [w for w in re.findall(r"\\text\{([^{}]*)\}", text) if re.search(r"[A-Za-z]{2}", w)]


def skeleton(unit):
    """The parts of a unit that a translation keeps."""
    code = re.findall(r"`[^`]+`", unit)
    rest = re.sub(r"`[^`]+`", " ", unit)
    math = [re.sub(r"\s+", " ", m) for m in MATH.findall(rest)]
    rest = MATH.sub(" ", rest)
    links = [(m[0], m[2].split("#")[0]) for m in LINK.findall(rest)]
    rest = LINK.sub(lambda m: " " + m[2] + " ", rest)
    keys = [k for _, k in CITATION.findall(rest)]
    rest = CITATION.sub(" ", rest)
    rest = re.sub(r"<[^>]*>", " ", rest)
    lines = unit.split("\n")
    table = lines[0].lstrip().startswith("|")
    return {
        "heading": (re.match(r"#*", unit)[0] if unit.startswith("#") else ""),
        "code": Counter(code), "formulas": Counter(math), "links": Counter(links), "citations": Counter(keys),
        "numbers": Counter(NUMBER.findall(rest)),
        "table": [len(re.findall(r"(?<!\\)\|", re.sub(r"`[^`]*`|\$[^$]*\$", "", x))) for x in lines] if table else [],
        "list": sum(bool(re.match(r"\s*(?:[*-]|\d+\.) ", x)) for x in lines) if not table else 0,
    }


def differences(english, turkish):
    """Problems of one translated unit as a list of texts."""
    a, b, out = skeleton(english), skeleton(turkish), []
    for part in a:
        if a[part] != b[part]:
            if isinstance(a[part], Counter):
                lost, extra = a[part] - b[part], b[part] - a[part]
                out.append(f"{part}: " + ", ".join(([f"missing {list(lost.elements())}"] if lost else []) + ([f"not in the original {list(extra.elements())}"] if extra else [])))
            else:
                out.append(f"{part}: {a[part]} in the original, {b[part]} in the translation")
    prose = CITATION.sub(" ", re.sub(r"`[^`]+`|\$[^$]*\$|\]\([^)]*\)", " ", turkish))
    if re.search(r"\d,\d", prose) and not re.search(r"\d,\d", CITATION.sub(" ", re.sub(r"`[^`]+`|\$[^$]*\$", " ", english))):
        out.append("a comma inside a number: the decimal sign is the point")
    left = re.findall(r"(?<![\w-])(?:the|and|with|which|from|that|are|is)(?![\w-])", prose)
    if len(left) > 1 and len(left) > 0.02 * len(prose.split()):
        out.append(f"English words are left: {left[:5]}")
    if turkish.count("**") != english.count("**"):
        out.append("number of ** differs")
    return out


# ---------------------------------------------------------------------------
# assembling
# ---------------------------------------------------------------------------

def _read(path, default):
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else default


def bibliography_unit(unit, address):
    """Entries stay as they are; the list of the sections is Turkish."""
    lines = []
    for line in unit.split("\n"):
        line = re.sub(r" Cited in (.*)$", lambda m: " Geçtiği yerler: " + re.sub(r"further reading in", "okuma önerileri,", m[1]), line)
        lines.append(address(line))
    return "\n".join(lines)


def assemble(name, turkish, addresses, texts):
    """Turkish chapter from the translated units (number -> text)."""
    original = (BOOK / name).read_text(encoding="utf-8")
    apart, out = separators(original), []

    def link(m):
        target, _, anchor = m[3].partition("#")
        if target.startswith("../"):
            target = "../" + target
        if anchor:
            anchor = addresses.get(target or name, {}).get(anchor, anchor)
        return f"{m[1]}[{m[2]}]({target}{'#' + anchor if anchor else ''})"

    def address(text):
        parts = re.split(r"(`[^`]+`)", text)
        return "".join(p if k % 2 else LINK.sub(link, p) for k, p in enumerate(parts))

    for k, (kind, unit) in enumerate(units(original)):
        if kind == "block":
            text = formula(unit, texts) if "```math" in unit else unit
        elif name == LIST and ENTRY.match(unit):
            text = bibliography_unit(unit, address)
        else:
            text = turkish[k].strip("\n")
            text = CITATION.sub(lambda m: f"[{m[1].replace(' et al.', ' vd.').replace(' and ', ' ve ')}][{m[2]}]", text)
            text = address(re.sub(MATH, lambda m: formula(m[0], texts), text))
        out.append(("\n\n" if apart[k] else "\n") + text if out else text)
    definitions = [line for line in original.split("\n") if DEFINITION.match(line)]
    return "".join(out) + "\n" + ("\n" + "\n".join(definitions) + "\n" if definitions else "")


def _addresses(turkish_headings):
    """file -> English address of a heading -> Turkish address."""
    out = {}
    for name, there in turkish_headings.items():
        here = headings((BOOK / name).read_text(encoding="utf-8"))
        if len(here) == len(there):
            out[name] = {slug(a): slug(b) for a, b in zip(here, there)}
    return out


def names():
    return sorted(p.name for p in BOOK.glob("*.md"))


def known(name, sources):
    """fingerprint -> Turkish text of the units that were translated before (links still with their Turkish addresses)."""
    path = TURKISH / name
    if not path.exists() or name not in sources:
        return {}
    there = [u for kind, u in units(path.read_text(encoding="utf-8")) if kind == "prose"]
    return dict(zip(sources[name], there)) if len(there) == len(sources[name]) else {}


def read_translations(folder, name):
    """Units of the files ``<chapter>*.tr.md`` of the translators."""
    out = {}
    for path in sorted(Path(folder).glob(name[:-3] + "*.tr.md")):
        for m in re.finditer(r"^%% (\d+)[^\n]*\n(.*?)(?=^%% \d+|\Z)", path.read_text(encoding="utf-8"), flags=re.S | re.M):
            k = int(m[1]) - 1                       # a long list can be continued in the next file under the same number
            out[k] = (out[k] + "\n" if k in out else "") + m[2].strip("\n")
    return out


def _undo(text, name):
    """Links of a chapter that exists as its translator wrote them: addresses are found again when the chapter is built."""
    return LINK.sub(lambda m: f"{m[1]}[{m[2]}]({m[3][3:] if m[3].startswith('../../') else m[3]})", text)


def export(folder, only=()):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    sources = _read(SOURCES, {})
    for name in names():
        if only and not any(o in name for o in only):
            continue
        old, out, todo = known(name, sources), [], 0
        for k, (kind, unit) in enumerate(units((BOOK / name).read_text(encoding="utf-8"))):
            if name == LIST and ENTRY.match(unit):
                continue
            if kind == "block":
                out.append(f"%% {k + 1} BLOCK (only to read, leave it out)\n{unit}")
            elif fingerprint(unit) not in old:
                todo += 1
                out.append(f"%% {k + 1}\n{unit}")
        if todo:
            (folder / (name[:-3] + ".en.md")).write_text("\n\n".join(out) + "\n", encoding="utf-8")
            print(f"{name}: {todo} units to translate")


def verify(folder, only=()):
    """Problems of the translated units in ``folder``."""
    problems = []
    for name in names():
        if only and not any(o in name for o in only):
            continue
        new, wanted = read_translations(folder, name), set()
        for k, (kind, unit) in enumerate(units((BOOK / name).read_text(encoding="utf-8"))):
            if kind == "block" or (name == LIST and ENTRY.match(unit)):
                continue
            wanted.add(k)
            if k in new:
                problems += [f"{name} unit {k + 1}: {p}" for p in differences(unit, new[k])]
        if wanted - set(new):
            problems.append(f"{name}: no translation of the units {sorted(k + 1 for k in wanted - set(new))}")
        if set(new) - wanted:
            problems.append(f"{name}: units that must be left out {sorted(k + 1 for k in set(new) - wanted)}")
    return problems


def build(folder, only=(), partial=False):
    """Write the Turkish chapters; returns the problems."""
    sources, texts, problems = _read(SOURCES, {}), _read(FORMULA_TEXTS, {}), []
    chapters, titles = {}, {}
    for name in names():
        original = units((BOOK / name).read_text(encoding="utf-8"))
        old, new, turkish = known(name, sources), read_translations(folder, name), {}
        for k, (kind, unit) in enumerate(original):
            if kind == "block" or (name == LIST and ENTRY.match(unit)):
                continue
            if k in new:
                turkish[k] = new[k]
                problems += [f"{name} unit {k + 1}: {p}" for p in differences(unit, new[k])] if not only or any(o in name for o in only) else []
            elif fingerprint(unit) in old:
                turkish[k] = _undo(old[fingerprint(unit)], name)
            elif partial:
                turkish[k] = unit
        wanted = [k for k, (kind, unit) in enumerate(original) if kind == "prose" and not (name == LIST and ENTRY.match(unit))]
        absent = [k + 1 for k in wanted if k not in turkish]
        if absent:
            if not only or any(o in name for o in only):
                problems.append(f"{name}: no translation of the units {absent[:12]}{' ...' if len(absent) > 12 else ''}")
            continue
        chapters[name] = turkish
        titles[name] = [turkish[k].lstrip("#").strip() for k in wanted if re.match(r"#+ ", original[k][1])]
    addresses = _addresses(titles)
    TURKISH.mkdir(exist_ok=True)
    for name, turkish in chapters.items():
        if only and not any(o in name for o in only):
            continue
        (TURKISH / name).write_text(assemble(name, turkish, addresses, texts), encoding="utf-8")
        sources[name] = [fingerprint(u) for kind, u in units((BOOK / name).read_text(encoding="utf-8")) if kind == "prose"]
    SOURCES.write_text(json.dumps(sources, indent=0, sort_keys=True) + "\n", encoding="utf-8")
    return problems


# ---------------------------------------------------------------------------
# check
# ---------------------------------------------------------------------------

def check():
    """Problems of the Turkish edition as a list of texts."""
    sources, texts, problems, titles = _read(SOURCES, {}), _read(FORMULA_TEXTS, {}), [], {}
    for name in names():
        if (TURKISH / name).exists():
            titles[name] = headings((TURKISH / name).read_text(encoding="utf-8"))
    addresses = {n: set(map(slug, t)) for n, t in titles.items()}
    for name in names():
        path = TURKISH / name
        if not path.exists():
            problems.append(f"tr/{name} is missing")
            continue
        here, there = (units(p.read_text(encoding="utf-8")) for p in (BOOK / name, path))
        if [k for k, _ in here] != [k for k, _ in there]:
            problems.append(f"tr/{name}: the units do not correspond to those of the English chapter ({len(there)} and {len(here)})")
            continue
        prints = iter(sources.get(name, []))
        for k, ((kind, a), (_, b)) in enumerate(zip(here, there), 1):
            if kind == "block":
                if b != (formula(a, texts) if "```math" in a else a):
                    problems.append(f"tr/{name} unit {k}: program, output or formula differs from the English chapter")
                missing = [w for w in words_of_formulas(a) if w not in texts] if "```math" in a else []
                problems += [f"tr/{name} unit {k}: no Turkish text for {w!r} in a formula" for w in missing]
                continue
            if fingerprint(a) != next(prints, None):
                problems.append(f"tr/{name} unit {k}: the English text has changed: {a[:60]!r}")
            if name == LIST and ENTRY.match(a):
                continue
            a = MATH.sub(lambda m: formula(m[0], texts), re.sub(r"\]\(\.\./", "](../../", a))
            problems += [f"tr/{name} unit {k}: {p}" for p in differences(a, b)]
            for _, _, target in LINK.findall(re.sub(r"`[^`]+`", "", b)):
                file, _, anchor = target.partition("#")
                if target.startswith(("http", "../")):
                    continue
                if file and not (TURKISH / file).exists():
                    problems.append(f"tr/{name} unit {k}: {file} does not exist")
                elif anchor and anchor not in addresses.get(file or name, ()) and (file or name) != LIST:
                    problems.append(f"tr/{name} unit {k}: no heading {target}")
    return problems


def main(argv):
    if not argv:
        problems = check()
    elif argv[0] == "export":
        export(argv[1], argv[2:])
        return 0
    elif argv[0] == "verify":
        problems = verify(argv[1], argv[2:])
    else:
        problems = build(argv[1], [a for a in argv[2:] if a != "--partial"], "--partial" in argv)
    for p in problems:
        print(p)
    print(f"{len(problems)} problems" if problems else "the Turkish edition is complete and up to date" if not argv else "no problems")
    return bool(problems)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
