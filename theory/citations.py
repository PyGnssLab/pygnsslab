"""Citations of the theory book: links to the bibliography, and from the bibliography back to the sections.

    python theory/citations.py            check
    python theory/citations.py --write    link new citations and renew the lists "Cited in" of the bibliography

Write a citation as plain text, ``(Marini, 1972)`` or ``Marini (1972)``, several as ``(Marini, 1972; Niell, 1996)``, and run the
second command.  It becomes ``[Marini, 1972][marini-1972]``; the addresses of the links are collected at the end of the file.
A new source gets an entry in ``appendix-e-bibliography.md`` that starts with ``* <a id="marini-1972"></a>``.
"""

import re
import sys
from pathlib import Path

BOOK = Path(__file__).parent
LIST = "appendix-e-bibliography.md"
ENTRY = re.compile(r'^\* <a id="([a-z0-9-]+)"></a>(.*?)(?: Cited in .*)?$')
DEFINITION = re.compile(r"^\[[a-z0-9-]+\]: " + re.escape(LIST) + r"#[a-z0-9-]+$")
#: a citation that is not linked: (Name, 1997), Name (1997)
PLAIN = re.compile(r"\b(?![IE]TRF)[A-ZÄÖÜØ][\w-]+(?:\set\sal\.|\sand\s[A-ZÄÖÜØ][\w-]+)?(?:,\s(?:19|20)\d\d[a-z]?(?=[;,)])|\s\((?:19|20)\d\d[a-z]?[,)])")
#: names of documents without author and year
DOCUMENTS = {
    "is-gps-200": "IS-GPS-200", "is-gps-705": "IS-GPS-705", "is-qzss-pnt": "IS-QZSS-PNT", "galileo-icd": "Galileo OS SIS ICD",
    "beidou-icd": "BeiDou ICD", "glonass-icd": "GLONASS ICD", "navic-icd": "NavIC ICD", "epsg": "EPSG Geodetic Parameter Dataset",
    "us-standard-atmosphere-1976": "U.S. Standard Atmosphere, 1976",
}


def name_and_year(key, entry):
    """``("Pi et al.", "1997")`` for an entry that starts with ``Pi X, Mannucci AJ, ... (1997)``."""
    if key in DOCUMENTS:
        return DOCUMENTS[key], ""
    head = re.match(r"(.*?)\s*(?:\(eds?\)\s*)?\((\d{4}[a-z]?)\)", entry)
    authors = [re.sub(r"\s+[A-ZØÖÄÉ][A-Za-zÉ-]{0,4}$", "", a.strip()) for a in head[1].split(",") if a.strip()]
    if "et al." in authors or len(authors) > 2:
        return f"{authors[0]} et al.", head[2]
    return " and ".join(authors), head[2]


def bibliography():
    """key -> (name, year) of the entries, in the order of the file."""
    lines = (BOOK / LIST).read_text(encoding="utf-8").split("\n")
    found = [ENTRY.match(line) for line in lines]
    return {m[1]: name_and_year(m[1], m[2]) for m in found if m}


def _outside_code_and_links(text, change):
    """Apply ``change`` to the parts of a paragraph that are neither code, formula, link nor picture."""
    parts = re.split(r"(`[^`]*`|\$[^$]*\$|!?\[[^\]]*\]\([^)]*\)|\[[^\]]*\]\[[a-z0-9-]+\])", text)
    return "".join(p if k % 2 else change(p) for k, p in enumerate(parts))


def _linker(sources):
    """Function that links the plain citations of a text."""
    rules = []
    for key, (name, year) in sorted(sources.items(), key=lambda s: -len(s[1][0])):
        name = r"\s".join(re.escape(word) for word in name.split())             # there may be a line break in the name
        if year:
            rules.append((re.compile(rf"(?<![\w-]){name}(?:,\s{year}(?![\d\w])|\s\({year}\))"), key))
        else:
            rules.append((re.compile(rf"(?<![\w-]){name}(?![\w-])"), key))

    def link(text):
        for rule, key in rules:
            text = _outside_code_and_links(text, lambda t: rule.sub(lambda m: f"[{m[0]}][{key}]", t))
        return text
    return link


def slug(heading):
    """Address of a heading on GitHub (and on the website)."""
    return re.sub(r"[^\w\s-]", "", re.sub(r"[`*]", "", heading).lower()).strip().replace(" ", "-")


def chapters():
    return [p for p in sorted(BOOK.glob("*.md")) if p.name not in (LIST, "README.md")]


def process(path, link):
    """New text of a chapter, its citations as ``(key, number of the section, address of the section)``, the keys that are used, and
    citations that are not in the bibliography."""
    lines = path.read_text(encoding="utf-8").rstrip("\n").split("\n")
    while lines and (DEFINITION.match(lines[-1]) or not lines[-1].strip()):
        lines.pop()
    chapter = path.name[:2].lstrip("0") if path.name[:2].isdigit() else path.name[9].upper()
    cited, used, unknown, code, section = [], [], [], False, (chapter, path.name)
    out, paragraph = [], []

    def close():
        """Link the citations of the paragraph that ends here."""
        if paragraph:
            text = link("\n".join(paragraph))
            _outside_code_and_links(text, lambda t: unknown.extend(PLAIN.findall(t)) or t)
            for key in re.findall(r"\]\[([a-z0-9-]+)\]", text):
                used.append(key)
                if section:
                    cited.append((key, *section))
            out.append(text)
            paragraph.clear()

    for line in lines:
        fence = line.lstrip().startswith("```")
        if not fence and not code and line.strip() and not line.startswith("#"):
            paragraph.append(line)
            continue
        close()
        out.append(line)
        if fence:
            code = not code
        elif not code and line.startswith("## "):
            title = line[3:].strip()
            number = re.match(r"([A-F]?\d*\.\d+)\.? ", title)
            section = (number[1], f"{path.name}#{slug(title)}" if "$" not in title else path.name) if number else None
            if title == "Further reading":
                section = f"further reading in {chapter}", f"{path.name}#further-reading"
    close()
    lines = out
    if used:
        lines += ["", *(f"[{key}]: {LIST}#{key}" for key in sorted(set(used)))]
    return "\n".join(lines) + "\n", cited, set(used), unknown


def run(write=False):
    """Problems as a list of texts; with ``write`` the files are renewed first."""
    sources = bibliography()
    link = _linker(sources)
    problems, where = [], {key: [] for key in sources}
    for path in chapters():
        text, cited, used, unknown = process(path, link)
        problems += [f"{path.name}: {name} is not in the bibliography" for name in unknown]
        problems += [f"{path.name}: [{key}] is not in the bibliography" for key in sorted(used - set(sources))]
        if text != path.read_text(encoding="utf-8"):
            if write:
                path.write_text(text, encoding="utf-8")
            else:
                problems.append(f"{path.name}: citations without a link")
        for key, number, address in cited:
            if key in where and (number, address) not in where[key]:
                where[key].append((number, address))
    for key, places in where.items():                                       # the lists for further reading count only if there is nothing else
        where[key] = [p for p in places if not p[0].startswith("further")] or places
    lines = (BOOK / LIST).read_text(encoding="utf-8").split("\n")
    for k, line in enumerate(lines):
        m = ENTRY.match(line)
        if not m:
            if line.startswith("* "):
                problems.append(f"{LIST}: no key: {line[:60]}")
            continue
        places = ", ".join(f"[{number}]({address})" for number, address in where[m[1]])
        if not places:
            problems.append(f"{LIST}: {m[1]} is not cited")
        lines[k] = f'* <a id="{m[1]}"></a>{m[2]}' + (f" Cited in {places}." if places else "")
    if "\n".join(lines) != (BOOK / LIST).read_text(encoding="utf-8"):
        if write:
            (BOOK / LIST).write_text("\n".join(lines), encoding="utf-8")
        else:
            problems.append(f"{LIST}: the lists of the sections are not up to date")
    return problems


if __name__ == "__main__":
    found = run("--write" in sys.argv[1:])
    print("\n".join(found) if found else "all citations are linked, all sources are cited")
    sys.exit(1 if found else 0)
