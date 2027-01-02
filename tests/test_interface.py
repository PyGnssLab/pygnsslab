"""The public interface (``docs/interface.md``) stays as it is.

``interface.json`` holds the names, arguments and default values.  After an intended change:

    python tests/test_interface.py --write
"""

import argparse
import contextlib
import dataclasses
import importlib
import inspect
import io
import json
import re
import shlex
import tempfile
import warnings
from pathlib import Path

import numpy as np
import pytest

from pygnsslab import cli, extensions, pipeline
from pygnsslab._renamed import renamed_arguments, renamed_fields
from pygnsslab.positioning.ppp import PPPConfig
from pygnsslab.positioning.ppp_uc import UCPPPConfig
from pygnsslab.positioning.spp import SPPConfig
from pygnsslab.positioning.relative import RelativeConfig
from pygnsslab.positioning.solution import PositionSolution

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FILE = HERE / "interface.json"


def public() -> dict:
    """Module -> names, from the table in ``docs/interface.md``."""
    text = (ROOT / "docs" / "interface.md").read_text(encoding="utf-8")
    table = text.split("## Python\n")[1].split("\n## ")[0]
    rows = re.findall(r"(?m)^\| `([\w.]+)` \| (.*) \|$", table)
    return {module: re.findall(r"`(\w+)`", names) for module, names in rows}


def _value(v) -> str:
    return re.sub(r" at 0x[0-9a-f]+", "", repr(v)).replace(str(Path.home()), "~")


def _arguments(function) -> dict:
    out = {}
    for p in inspect.signature(function).parameters.values():
        if p.name in ("self", "cls"):
            continue
        out[("*" if p.kind == p.VAR_POSITIONAL else "**" if p.kind == p.VAR_KEYWORD else "") + p.name] = "(required)" if p.default is p.empty else _value(p.default)
    return out


def _class(cls) -> dict:
    if issubclass(cls, Exception):
        return {}
    if dataclasses.is_dataclass(cls):
        out = {f.name: "(required)" if f.default is f.default_factory is dataclasses.MISSING else _value(f.default) if f.default is not dataclasses.MISSING
               else _value(f.default_factory()) if not dataclasses.is_dataclass(f.default_factory) else f.default_factory.__name__ for f in dataclasses.fields(cls)}
    else:
        out = {"()": _arguments(cls)}
    for name, item in sorted(vars(cls).items()):
        if name.startswith("_") or name in out or name in getattr(cls, "_renamed", ()):
            continue
        item = item.__func__ if isinstance(item, (classmethod, staticmethod)) else item
        out[f".{name}"] = _arguments(item) if inspect.isfunction(item) else "attribute"
    return out


def _solution() -> dict:
    """Attributes of a solution and the columns of its CSV file."""
    sol = PositionSolution(np.array(["2026-01-01", "2026-01-02"], dtype="datetime64[ns]"))
    sol.xyz[:] = 4e6, 1e6, 4.8e6
    with tempfile.TemporaryDirectory() as folder:
        sol.write_csv(Path(folder) / "a.csv", sol.xyz[0], "utm")
        columns = (Path(folder) / "a.csv").read_text().splitlines()[0]
    return {"attributes": sorted(k for k in vars(sol) if not k.startswith("_")), "columns": columns.split(",")}


def interface() -> dict:
    python = {}
    for module, names in public().items():
        found = importlib.import_module(f"pygnsslab.{module}")
        for name in names:
            item = getattr(found, name)
            python[f"{module}.{name}"] = _class(item) if inspect.isclass(item) else _arguments(item)
    commands = {}
    choices = next(a for a in cli.build_parser()._actions if isinstance(a, argparse._SubParsersAction)).choices
    plugins = dict(extensions.commands.own())
    for name, parser in choices.items():
        if name in plugins:                     # of another test
            continue
        actions = [a for a in parser._actions if a.dest != "help"]
        commands[name] = {" ".join(a.option_strings) or a.dest: _value(a.default) if a.option_strings and not isinstance(a, argparse._StoreFalseAction)
                          else a.dest for a in actions}
    return {"python": python, "solution": _solution(), "commands": commands, "extensions": {k: [n for n in r.names() if n not in dict(r.own())] for k, r in extensions.REGISTRIES.items()}}


def _flat(d, path="") -> dict:
    """One entry per name; the order matters only for lists of columns."""
    if isinstance(d, list) and not path.endswith("columns"):
        d = dict.fromkeys(d, "available")
    if isinstance(d, dict) and d:
        return {k: v for name, part in d.items() for k, v in _flat(part, f"{path} {name}").items()}
    return {path.strip(): d}


def test_nothing_changed():
    old, new = _flat(json.loads(FILE.read_text(encoding="utf-8"))), _flat(interface())
    gone = [k for k in old if k not in new]
    changed = [f"{k}: {old[k]} -> {new[k]}" for k in old if k in new and old[k] != new[k]]
    added = [k for k in new if k not in old]
    assert not gone and not changed, "the public interface changed (docs/interface.md):\n" + "\n".join([f"gone: {k}" for k in gone] + changed)
    assert not added, "new in the public interface; python tests/test_interface.py --write\n" + "\n".join(added)


def test_the_first_arguments_keep_their_order():
    old = json.loads(FILE.read_text(encoding="utf-8"))["python"]
    for name, arguments in interface()["python"].items():
        required = lambda d: [k for k, v in d.items() if v == "(required)"]  # noqa: E731
        assert required(arguments) == required(old[name]), name


def _blocks(path: Path):
    return re.findall(r"(?ms)^```(\w*)\n(.*?)^```$", path.read_text(encoding="utf-8"))


DOCUMENTS = [ROOT / "README.md", *(p for p in sorted((ROOT / "docs").rglob("*.md")) if "_build" not in p.parts)]


def test_documents_use_only_the_public_interface():
    names = public()
    inside = {f"{m}.{n}" for m, v in names.items() for n in v}
    unknown = []
    for path in DOCUMENTS:
        for language, code in _blocks(path):
            for module, imported in re.findall(r"(?m)^\s*from pygnsslab\.([\w.]+) import \(?([\w, \n]+?)\)?$", code) if language == "python" else ():
                unknown += [f"{path.name}: {module}.{n}" for n in re.findall(r"\w+", re.sub(r" as \w+", "", imported)) if f"{module}.{n}" not in inside and f"{module}.{n}" not in names]
    assert not unknown, "\n".join(sorted(set(unknown)))


def test_documented_commands_are_accepted():
    parser, wrong, count = cli.build_parser(), [], 0
    for path in [*DOCUMENTS, *sorted((ROOT / "theory").glob("*.md"))]:
        for language, block in _blocks(path):
            for line in re.sub(r"\\\n\s*", " ", block).splitlines() if language not in ("python", "math") else ():
                m = re.match(r"\s*(?:\$ )?pygnsslab ([a-z-].*)", line)
                if not m:
                    continue
                words = [{"X": "1", "Y": "2", "Z": "3"}.get(w, w) for w in shlex.split(m[1].split(" ...")[0], comments=True)]
                count += 1
                message = io.StringIO()
                try:
                    with contextlib.redirect_stderr(message):
                        parser.parse_args(words)
                except SystemExit as stop:
                    if stop.code == 0:                                # --version
                        continue
                    wrong.append(f"{path.name}: {m[1]}: {message.getvalue().splitlines()[-1]}")
    assert count > 50 and not wrong, "\n".join(wrong)


def test_options_have_to_be_written_in_full(capsys):
    with pytest.raises(SystemExit):
        cli.build_parser().parse_args(["ppp", "WTZR", "--sys", "GE"])
    assert "unrecognized arguments: --sys" in capsys.readouterr().err


def test_same_options_in_all_commands():
    parse = cli.build_parser().parse_args
    ins = ["ins", "a", "b", "--lever-arm", "0", "0", "0"]
    for words in (["ppp", "a"], ["spp", "a"], ["relative", "a", "b"], ["convert", "a"], ["roti", "a"]):
        assert {getattr(parse([*words, option, "x"]), "output" if words[0] == "convert" else "out") for option in ("-o", "--out", "--output")} == {"x"}
    assert [parse(["ppp", "a", *o]).ar for o in ([], ["--ar"], ["--float"])] == [False, True, False]
    for words in (["ppp-uc", "a"], ["relative", "a", "b"], ins):
        assert [parse([*words, *o]).float for o in ([], ["--ar"], ["--float"])] == [False, False, True]
    assert [parse(["ppp", "a", *o]).smoothing for o in ([], ["--smooth"], ["--no-smoothing"])] == [None, True, False]
    assert [parse(["relative", "a", "b", *o]).smoothing for o in ([], ["--smooth"], ["--smoothing"], ["--no-smoothing"])] == [False, True, True, False]
    assert [parse([*ins, *o]).smoothing for o in ([], ["--smoothing"], ["--no-smoothing"], ["--forward"])] == [True, True, False, False]


def test_documented_entries_of_solutions(data):
    """The table in ``docs/interface.md`` against solutions of the three engines."""
    text = (ROOT / "docs" / "interface.md").read_text(encoding="utf-8").split("## What a solution contains")[1].split("\n## ")[0]
    info, extra = (set(re.findall(rf'(?m)`{k}\["(\w+)"\]`', "\n".join(line for line in text.splitlines() if line.startswith("| `")))) for k in ("info", "extra"))
    assert {"final_fixed", "a_priori_sigma", "float_final_cov"} <= info and extra == {"fixed", "ztd", "unresolved_outlier"}
    code = pipeline.spp_files(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz", data / "brdc1000.24n.gz", SPPConfig(systems="G", outlier_test="redundancy"))
    assert "unresolved_outlier" in code.extra and {"station", "systems", "signals"} <= set(code.info)
    extra -= {"unresolved_outlier"}
    rover, base = data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz", data / "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz"
    name = lambda kind: data / f"COD0OPSFIN_20241000000_{kind}"  # noqa: E731
    files = dict(sp3=name("ORB_sample.SP3.gz"), clk=name("CLK_sample.CLK.gz"), bias=name("OSB_GPS_sample.BIA.gz"), antex=data / "igs20_sample.atx.gz")
    sol = pipeline.ppp_files(rover, config=PPPConfig(systems="G", interval=300.0, ambiguity_resolution=True), **files)
    assert info <= set(sol.info) and extra <= set(sol.extra)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        uncombined = pipeline.ppp_uc_files(rover, config=UCPPPConfig(systems="G", frequencies=2, mode="static", interval=300.0), **files)
    assert info - {"float_final_xyz", "float_final_cov"} <= set(uncombined.info) and extra <= set(uncombined.extra)
    assert uncombined.info["final_fixed"] is False and uncombined.summary().count("final position float") == 1
    baseline = pipeline.relative_files(rover, base, data / "brdc1000.24n.gz", config=RelativeConfig(systems="G", interval=300.0))
    assert info - {"float_final_xyz", "float_final_cov"} <= set(baseline.info) and extra - {"ztd"} <= set(baseline.extra)


# ---------------------------------------------------------------------------
# old names
# ---------------------------------------------------------------------------

def test_old_arguments():
    @renamed_arguments(old="new")
    def f(a, new=1):
        return a, new

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert f(1, new=2) == (1, 2) and f(1) == (1, 1)
    with pytest.warns(FutureWarning, match=r"f\(\): 'old' is now called 'new'") as caught:
        assert f(1, old=3) == (1, 3)
    assert caught[0].filename == __file__                   # the warning points to the caller
    with pytest.raises(TypeError, match="both given"):
        f(1, old=3, new=4)
    assert list(inspect.signature(f).parameters) == ["a", "new"]


def test_old_settings():
    @renamed_fields(old="new")
    @dataclasses.dataclass
    class Settings:
        new: int = 1

    with pytest.warns(FutureWarning, match="Settings: 'old' is now called 'new'") as caught:
        s = Settings(old=5)
    assert s.new == 5 and caught[0].filename == __file__
    with pytest.warns(FutureWarning):
        assert s.old == 5
    with pytest.warns(FutureWarning):
        s.old = 6
    assert dataclasses.replace(s) == Settings(new=6) and [f.name for f in dataclasses.fields(s)] == ["new"]
    with pytest.warns(FutureWarning):
        assert RelativeConfig(troposphere=False).correct_troposphere is False
    with pytest.warns(FutureWarning):
        assert extensions.apply_settings(PPPConfig(), ["beidou2_ambiguity_resolution=true"]).beidou2_ar is True


def test_old_order_of_arguments(tmp_path):
    from pygnsslab.positioning.adjustment import Baseline, read_baselines, write_baselines

    lines = [Baseline("A", "B", np.array([1.0, 2.0, 3.0]), np.eye(3))]
    write_baselines(lines, tmp_path / "new.csv")
    with pytest.warns(FutureWarning, match="baselines, path"):
        write_baselines(tmp_path / "old.csv", lines)
    assert (tmp_path / "new.csv").read_text() == (tmp_path / "old.csv").read_text() and len(read_baselines(tmp_path / "old.csv")) == 1


def test_version_is_the_same_everywhere():
    root = Path(__file__).resolve().parents[1]
    first = lambda pattern, name: re.search(pattern, (root / name).read_text(encoding="utf-8"), flags=re.M)  # noqa: E731
    version = first(r'^__version__ = "(.+)"', "src/pygnsslab/__init__.py")[1]
    assert first(r'^version = "(.+)"', "pyproject.toml")[1] == version
    cited = first(r"^version: (.+)\ndate-released: (.+)", "CITATION.cff")
    released = first(r"^## (\d\S+) \((\d{4}-\d\d-\d\d)\)", "CHANGELOG.md")
    assert cited.groups() == released.groups() and released[1] == version


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--write", action="store_true", required=True)
    a.parse_args()
    FILE.write_text(json.dumps(interface(), indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    print(FILE)
