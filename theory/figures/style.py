"""Common look of the figures of the theory book.

    from style import plt, save, BLUE, ORANGE, GREEN, GREY, INK
"""

import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.text  # noqa: E402
import matplotlib.ticker  # noqa: E402

BLUE, ORANGE, GREEN, RED, GREY, INK = "#2a7bd8", "#ee9013", "#2f8f5b", "#c8443c", "#8a949e", "#1f2a35"

plt.rcParams.update({
    "figure.figsize": (7.0, 3.6), "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": GREY,
    "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": "#e3e7eb", "grid.linewidth": 0.8, "axes.axisbelow": True, "lines.linewidth": 1.8, "legend.frameon": False,
    "axes.prop_cycle": plt.cycler(color=[BLUE, ORANGE, GREEN, RED, GREY]), "svg.fonttype": "path", "svg.hashsalt": "pygnsslab",
    "mathtext.fontset": "dejavusans",
})


HERE = Path(__file__).parent
TURKISH = HERE.parent / "tr" / "figures"
#: texts of the figures, numbers written as #: English -> Turkish
TEXTS = TURKISH / "texts.json"
_NUMBER = re.compile(r"(?<![A-Za-z_$\\{^])[-\u2212+]?\d+(?:\.\d+)?")


def template(text: str) -> str:
    """A text without its numbers, which can change when a figure is drawn again."""
    return _NUMBER.sub("#", text)


def translate(text: str, texts: dict, missing=None) -> str:
    """Turkish text of a label; texts without words stay as they are."""
    if not re.search(r"[A-Za-z]{2}", re.sub(r"\$[^$]*\$", "", text)):
        return re.sub(r"^([\d.]+) %$", r"%\1", text)                          # 95 % is written %95 in Turkish
    known = texts.get(template(text))
    if known is None:
        if missing is not None:
            missing.append(template(text))
        return text
    numbers = iter(_NUMBER.findall(text))
    return re.sub("#", lambda m: next(numbers), known)


class _Translated(matplotlib.ticker.Formatter):
    """Formatter of the tick labels of an axis in the other language."""

    def __init__(self, formatter, texts, missing):
        self.formatter, self.texts, self.missing = formatter, texts, missing

    def __call__(self, x, pos=None):
        return translate(self.formatter(x, pos), self.texts, self.missing)

    def format_ticks(self, values):
        return [translate(t, self.texts, self.missing) for t in self.formatter.format_ticks(values)]

    def get_offset(self):
        return translate(self.formatter.get_offset(), self.texts, self.missing)

    def set_locs(self, locs):
        self.formatter.set_locs(locs)


def _write(fig, path: Path) -> None:
    fig.savefig(path, bbox_inches="tight", metadata={"Date": None})
    short = lambda m: f"{float(m[0]):.1f}".rstrip("0").rstrip(".")  # noqa: E731
    text = re.sub(r'(?<= d=")[^"]*', lambda d: re.sub(r"-?\d+\.\d{2,}", short, d[0]), path.read_text(encoding="utf-8"))
    path.write_text(text, encoding="utf-8")


def save(fig, name: str) -> None:
    """Write ``theory/figures/<name>.svg`` with coordinates rounded to 0.1 points, and the same figure with
    Turkish texts as ``theory/tr/figures/<name>.svg``.  Texts that ``theory/tr/figures/texts.json`` does not contain are reported."""
    _write(fig, HERE / f"{name}.svg")
    texts, missing = json.loads(TEXTS.read_text(encoding="utf-8")) if TEXTS.exists() else {}, []
    ticks = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis, *((ax.zaxis,) if hasattr(ax, "zaxis") else ())):
            ticks |= {id(t) for t in axis.get_ticklabels(which="both")}
            axis.set_major_formatter(_Translated(axis.get_major_formatter(), texts, missing))
            axis.set_minor_formatter(_Translated(axis.get_minor_formatter(), texts, missing))
    for text in fig.findobj(matplotlib.text.Text):
        if id(text) not in ticks and text.get_text().strip():
            text.set_text(translate(text.get_text(), texts, missing))
    TURKISH.mkdir(parents=True, exist_ok=True)
    _write(fig, TURKISH / f"{name}.svg")
    plt.close(fig)
    for text in sorted(set(missing)):
        print(f"{name}: no Turkish text for {json.dumps(text, ensure_ascii=False)}")
