"""The pages of the Python reference (folder ``api``) and of the commands (``cli``): written anew with every build.

The names are those of the table in interface.md, the texts are the docstrings.
"""

import argparse
import importlib
import inspect
import re
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
PAGES = [
    ("pipeline", "Download and process", "One call from a station name or a file to the result.", ["pipeline"]),
    ("positioning", "Positioning engines", "For data that you have read yourself.",
     ["positioning.spp", "positioning.ppp", "positioning.ppp_uc", "positioning.relative", "positioning.network", "positioning.solution"]),
    ("positioning-parts", "Parts of the engines", "Ambiguities, motion, accuracy, cycle slips, networks of baselines.",
     ["positioning.ambiguity", "positioning.lambda_ar", "positioning.motion", "positioning.velocity", "positioning.realistic", "positioning.adjustment",
      "positioning.glonass_bias", "preprocess.cycle_slip", "preprocess.quality"]),
    ("inertial", "GNSS with an IMU", "", ["inertial"]),
    ("atmosphere", "Atmosphere and time series", "", ["atmosphere", "timeseries"]),
    ("files", "Files", "Readers and writers of the GNSS formats.", ["io", "io.bias", "io.orbex", "io.geo"]),
    ("data", "Download, orbits and models", "", ["download", "orbits.broadcast", "orbits.precise", "models.troposphere", "models.beidou", "models.gpt", "models.vmf3"]),
    ("coordinates", "Time, coordinates and signals", "", ["gtime", "coords", "frames", "projection", "geoid", "gnss"]),
    ("plot", "Figures and extensions", "", ["plot", "extensions"]),
]


def public() -> dict:
    """Module -> names, from the table of the public interface."""
    section = (HERE / "interface.md").read_text(encoding="utf-8").split("\n## Python\n")[1].split("\n## ")[0]
    return {m: re.findall(r"`(\w+)`", names) for m, names in re.findall(r"(?m)^\| `([\w.]+)` \| (.+?) \|$", section)}


def first_sentence(obj) -> str:
    text = re.sub(r"\s+", " ", (inspect.getdoc(obj) or "").split("\n\n")[0])
    text = re.sub(r":\w+:`~?([^`<]+?)(?: <[^`]+>)?`", lambda m: f"``{m[1].split('.')[-1]}``", text)
    return re.split(r"(?<=[.])\s", text)[0]


def write(path: Path, text: str) -> None:
    path.parent.mkdir(exist_ok=True)
    if not path.exists() or path.read_text(encoding="utf-8") != text:                     # unchanged pages are not built again
        path.write_text(text, encoding="utf-8", newline="\n")


def api_pages() -> None:
    names = public()
    left = set(names) - {m for *_, modules in PAGES for m in modules} - {"cli"}
    if left:
        raise RuntimeError(f"modules of interface.md without a page in _ext/api_pages.py: {sorted(left)}")
    index = ["Python reference", "================", "",
             "Every function, class and setting of :doc:`the public interface </interface>`, from the docstrings of the code. The guide explains when to use what.", "",
             ".. toctree::", "   :hidden:", "", *[f"   {p[0]}" for p in PAGES], ""]
    for file, title, text, modules in PAGES:
        page = [title, "=" * len(title), "", text, ""]
        index += [title, "-" * len(title), ""]
        for m in modules:
            module = importlib.import_module(f"pygnsslab.{m}")
            short = m == modules[0] and len(modules) == 1
            page += [] if short else [f"pygnsslab.{m}", "-" * (10 + len(m)), ""]
            page += [f".. module:: pygnsslab.{m}", ""]
            rows = [f"   * - :py:obj:`~pygnsslab.{m}.{n}`\n     - {first_sentence(getattr(module, n))}" for n in names[m] if hasattr(module, n)]
            table = [".. list-table::", "   :widths: 35 65", "   :class: names", "", *rows, ""]
            index += [f"``pygnsslab.{m}``", "", *table]
            page += table
            for n in names[m]:
                obj = getattr(module, n, None)
                if inspect.isclass(obj):
                    page += [f".. autoclass:: pygnsslab.{m}.{n}", ""]
                elif callable(obj):
                    page += [f".. autofunction:: pygnsslab.{m}.{n}", ""]
        write(HERE / "api" / f"{file}.rst", "\n".join(page) + "\n")
    write(HERE / "api" / "index.rst", "\n".join(index) + "\n")


def escape(text: str) -> str:
    return re.sub(r"([\\*`|_])", r"\\\1", text)


def words(action) -> str:
    """The value of an option as in its help: ``--start TIME``."""
    if action.nargs == 0:
        return ""
    name = action.metavar or ("{" + ",".join(map(str, action.choices)) + "}" if action.choices else action.dest.upper())
    name = " ".join(name) if isinstance(name, tuple) else name if not isinstance(action.nargs, int) else " ".join([name] * action.nargs)
    return " " + name + (" ..." if action.nargs in ("+", "*") else "")


def cli_pages() -> None:
    """One page per command; the list on the page of the command line is made here, too."""
    from pygnsslab.cli import build_parser

    sub = next(a for a in build_parser()._actions if isinstance(a, argparse._SubParsersAction))
    rows = []
    for entry in sub._choices_actions:
        name, parser = entry.dest, sub.choices[entry.dest]
        rows.append(f"| [`{name}`]({name}.rst) | {(entry.help or '').replace('|', '/')} |")
        usage = argparse.HelpFormatter(f"pygnsslab {name}", width=96)
        usage.add_usage(parser.usage, parser._actions, parser._mutually_exclusive_groups, prefix="")
        page = [f"pygnsslab {name}", "=" * (10 + len(name)), "", escape(parser.description or (entry.help or "").capitalize() + "."), "",
                "::", "", *["   " + line for line in usage.format_help().strip().splitlines()], "", f".. program:: pygnsslab {name}", ""]
        options = [a for a in parser._actions if a.help != argparse.SUPPRESS and not isinstance(a, argparse._HelpAction)]
        for title, group in (("Arguments", [a for a in options if not a.option_strings]), ("Options", [a for a in options if a.option_strings])):
            page += [title, "-" * len(title), ""] if group else []
            for a in group:
                text = (a.help or "") % {**vars(a), "prog": parser.prog}
                if a.default not in (None, False, argparse.SUPPRESS, []) and "default" not in text:
                    text += f" (default: {a.default})" if text else f"default: {a.default}"
                term = ", ".join(o + words(a) for o in a.option_strings) or words(a).strip()
                page += [f".. option:: {term}" if a.option_strings else f"``{term}``", "", *(["   " + escape(text), ""] if text else [])] if a.option_strings else [
                    f"``{term}``", f"   {escape(text) or '…'}", ""]
        page += [escape(parser.epilog), ""] if parser.epilog else []
        write(HERE / "cli" / f"{name}.rst", "\n".join(page))
    write(HERE / "cli" / "commands.txt", "| command | |\n|---|---|\n" + "\n".join(rows) + "\n")


SECTIONS = ("Parameters", "Attributes", "Returns", "Raises", "References", "Notes", "Examples")


def sections(app, what, name, obj, options, lines) -> None:
    """Headings of the docstrings become small titles, ``name : text`` becomes a list of definitions."""
    out, k, inside = [], 0, None
    while k < len(lines):
        line = lines[k]
        if k + 1 < len(lines) and line.strip() in SECTIONS and re.fullmatch(r"\s*-{3,}\s*", lines[k + 1]):
            inside = line.strip()
            out += ["", f".. rubric:: {inside}", ""]
            k += 2
            continue
        m = re.match(r"([\w*`, .]+?) : (.*)", line) if inside in ("Parameters", "Attributes", "Returns", "Raises") else None
        if m:
            out += ["", ", ".join(f"``{n.strip(' `')}``" for n in m[1].split(",")), f"    {m[2]}"]
        else:
            out.append(line)
        k += 1
    lines[:] = out


def setup(app):
    app.connect("config-inited", lambda app, config: (api_pages(), cli_pages()))
    app.connect("autodoc-process-docstring", sections)
    return {"parallel_read_safe": True}
