"""The page on PyPI is the README, with addresses that work outside of GitHub (setup.py)."""

import importlib.util
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _setup():
    spec = importlib.util.spec_from_file_location("setup_of_pygnsslab", ROOT / "setup.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _links(text):
    text = re.sub(r"(?ms)^```.*?^```$", "", text)
    return re.findall(r"\]\(([^)\s]+)\)", text) + re.findall(r'(?:src|srcset|href)="([^"]+)"', text)


def test_every_link_of_the_description_leads_somewhere():
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    setup = _setup()
    links = _links(setup.description(readme, "v" + setup.version()))
    assert len(links) == len(_links(readme)) > 50
    files = 0
    for link in links:
        assert re.match(r"https?://", link), link
        m = re.match(rf"https://(?:github\.com|raw\.githubusercontent\.com)/{setup.REPOSITORY}/(?:(?:blob|tree)/)?v{re.escape(setup.version())}/([^#]+)", link)
        if m:
            files += 1
            assert (ROOT / m[1]).exists(), link
    assert files > 40


def test_links_of_the_description():
    change = lambda text: _setup().description(text, "v9.9")  # noqa: E731
    blob, raw = "https://github.com/PyGnssLab/pygnsslab/blob/v9.9/", "https://raw.githubusercontent.com/PyGnssLab/pygnsslab/v9.9/"
    assert change("see [a](docs/a.md#b), [c](#c-d) and [e](https://x.org)") == f"see [a]({blob}docs/a.md#b), [c]({blob}README.md#c-d) and [e](https://x.org)"
    assert change("![p](docs/p.png) [d](studies/)") == f"![p]({raw}docs/p.png) [d]({blob.replace('blob', 'tree')}studies/)"
    assert change("[![i](https://i.org/b.svg)](LICENSE)") == f"[![i](https://i.org/b.svg)]({blob}LICENSE)"
    assert change('<img src="a.svg" alt="x">') == f'<img src="{raw}a.svg" alt="x">'
    code = "```python\nx = [1](2)\n```"
    assert change(code) == code
