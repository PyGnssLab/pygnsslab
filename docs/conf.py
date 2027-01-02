"""The documentation at https://pygnsslab.github.io/pygnsslab/, made by Sphinx from this folder.

pip install -e ".[all]" -r docs/requirements.txt
sphinx-build -W --keep-going -b dirhtml docs docs/_build/html
"""

import inspect
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(HERE / "_ext"), str(ROOT / "src")]

import pygnsslab  # noqa: E402

project = "PyGNSSLab"
author = "Cemali Altuntas"
copyright = "PyGNSSLab, MIT licence"
version = release = pygnsslab.__version__

extensions = ["myst_parser", "sphinx.ext.autodoc", "sphinx.ext.linkcode", "sphinx.ext.intersphinx", "sphinx_copybutton", "sphinx_design",
              "sphinxext.opengraph", "api_pages"]
exclude_patterns = ["_build", "guide.md", "requirements.txt"]
templates_path = ["_templates"]
myst_enable_extensions = ["colon_fence"]
myst_heading_anchors = 4
highlight_language = "none"
smartquotes = False                                       # "--date" stays as it is
intersphinx_mapping = {"python": ("https://docs.python.org/3", None), "numpy": ("https://numpy.org/doc/stable", None)}
if os.environ.get("DOCS_OFFLINE"):
    intersphinx_mapping = {}

html_theme = "furo"
html_title = "PyGNSSLab"
html_baseurl = "https://pygnsslab.github.io/pygnsslab/"
html_static_path = ["_static", "images/logo.svg", "images/logo-dark.svg"]
html_css_files = ["site.css"]
html_favicon = "_static/icon.svg"
html_show_sphinx = False
html_copy_source = False
html_sidebars = {"**": ["sidebar/brand.html", "sidebar/search.html", "sidebar/scroll-start.html", "sidebar/navigation.html", "sidebar/website.html",
                        "sidebar/scroll-end.html"]}
pygments_style = "site_style.Light"
pygments_dark_style = "site_style.Dark"
FONTS = {"font-stack": 'Archivo, "Helvetica Neue", Arial, sans-serif', "font-stack--headings": 'Archivo, "Helvetica Neue", Arial, sans-serif',
         "font-stack--monospace": 'ui-monospace, "Cascadia Mono", Menlo, Consolas, monospace'}
html_theme_options = {
    "sidebar_hide_name": True, "light_logo": "logo.svg", "dark_logo": "logo-dark.svg", "top_of_page_buttons": [],
    "light_css_variables": FONTS | {
        "color-brand-primary": "#0f3356", "color-brand-content": "#0f3356", "color-brand-visited": "#0f3356", "color-foreground-primary": "#2a4157",
        "color-foreground-secondary": "#4d647b", "color-foreground-muted": "#4d647b", "color-foreground-border": "#8ba3b8",
        "color-background-secondary": "#f4f8fb", "color-background-hover": "#e9f1f8", "color-background-hover--transparent": "#e9f1f800",
        "color-background-border": "#c9d8e5", "color-background-item": "#c9d8e5", "color-code-background": "#f1f6fa", "color-code-foreground": "#0f3356",
        "color-inline-code-background": "#e9f1f8", "color-highlight-on-target": "#fdf1dc", "color-signal": "#ee9013", "color-heading": "#0f3356",
        "color-api-name": "#0f3356", "color-api-pre-name": "#4d647b", "color-api-keyword": "#4d647b"},
    "dark_css_variables": FONTS | {
        "color-brand-primary": "#eef4fa", "color-brand-content": "#eef4fa", "color-brand-visited": "#eef4fa", "color-foreground-primary": "#c8d6e4",
        "color-foreground-secondary": "#93a9be", "color-foreground-muted": "#93a9be", "color-foreground-border": "#5c7690",
        "color-background-primary": "#0b1d30", "color-background-secondary": "#0e2439", "color-background-hover": "#122c46",
        "color-background-hover--transparent": "#122c4600", "color-background-border": "#2b4763", "color-background-item": "#2b4763",
        "color-code-background": "#0f273f", "color-code-foreground": "#dbe7f2", "color-inline-code-background": "#16344f",
        "color-highlight-on-target": "#3d3115", "color-signal": "#f5a02b", "color-heading": "#eef4fa",
        "color-api-name": "#eef4fa", "color-api-pre-name": "#93a9be", "color-api-keyword": "#93a9be"},
}
ogp_site_url = html_baseurl
ogp_image = "https://pygnsslab.github.io/assets/img/share.png"
ogp_site_name = "PyGNSSLab"
ogp_use_first_image = False
ogp_enable_meta_description = True

copybutton_exclude = ".linenos, .gp, .go"
autodoc_member_order = "bysource"
autodoc_typehints = "none"
add_module_names = False
toc_object_entries_show_parents = "hide"
autodoc_default_options = {"members": True, "undoc-members": False, "exclude-members": "__new__, __init__"}

GITHUB = "https://github.com/PyGnssLab/pygnsslab"
BOOK = "https://pygnsslab.github.io/theory/"


def linkcode_resolve(domain, info):
    """Link of every function and class to its lines on GitHub."""
    obj = sys.modules.get(info.get("module") or "")
    try:
        for part in info["fullname"].split("."):
            obj = getattr(obj, part)
        obj = inspect.unwrap(obj.fget if isinstance(obj, property) else obj)
        lines, first = inspect.getsourcelines(obj)
        name = Path(inspect.getsourcefile(obj)).resolve().relative_to(ROOT).as_posix()
    except (AttributeError, TypeError, OSError, ValueError):
        return None
    return f"{GITHUB}/blob/main/{name}#L{first}-L{first + len(lines) - 1}"


def address(link: str, origin: Path, page: Path) -> str:
    """A relative link of a file in the folder ``origin``, for a page in the folder ``page``.

    Pages of this folder stay relative; the book is on the website, everything else on GitHub.
    """
    path, _, anchor = link.partition("#")
    target, anchor = (origin / path).resolve(), f"#{anchor}" if anchor else ""
    if not target.exists():
        raise ValueError(f"link to missing {link} in {origin}")
    if target == ROOT / "CHANGELOG.md":
        target = HERE / "changelog.md"
    if HERE in target.parents:
        return os.path.relpath(target, page).replace(os.sep, "/") + anchor
    name = target.relative_to(ROOT).as_posix()
    if target.parent == ROOT / "theory" and target.suffix == ".md":
        return BOOK + ("" if target.name == "README.md" else target.stem + ".html") + anchor
    return f"{GITHUB}/{'tree' if target.is_dir() else 'blob'}/main/{name}{anchor}"


def prepare(app, docname, source):
    """Links that work on GitHub also work here; commands are coloured."""
    if docname.startswith(("api/", "cli/")) and docname != "cli/index":                    # made by api_pages.py
        return
    page = origin = (HERE / docname).parent
    if docname == "changelog":
        source[0], origin = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8"), ROOT
        app.env.note_dependency(str(ROOT / "CHANGELOG.md"))
    out = []
    for k, part in enumerate(re.split(r"(?ms)(^```.*?^```$)", source[0])):
        if k % 2:
            out.append(re.sub(r"\A```\n(?=\$? ?(?:pygnsslab|python|pip) )", "```bash\n", part))
        else:
            out.append(re.sub(r"\]\((?![a-z]+:|#)([^)\s]+)\)", lambda m: f"]({address(m[1], origin, page)})", part))
    source[0] = "".join(out)


def setup(app):
    app.connect("source-read", prepare)
