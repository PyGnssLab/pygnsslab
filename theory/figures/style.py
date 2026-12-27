"""Common look of the figures of the theory book.

    from style import plt, save, BLUE, ORANGE, GREEN, GREY, INK
"""

import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BLUE, ORANGE, GREEN, RED, GREY, INK = "#2a7bd8", "#ee9013", "#2f8f5b", "#c8443c", "#8a949e", "#1f2a35"

plt.rcParams.update({
    "figure.figsize": (7.0, 3.6), "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": GREY,
    "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": "#e3e7eb", "grid.linewidth": 0.8, "axes.axisbelow": True, "lines.linewidth": 1.8, "legend.frameon": False,
    "axes.prop_cycle": plt.cycler(color=[BLUE, ORANGE, GREEN, RED, GREY]), "svg.fonttype": "path", "svg.hashsalt": "pygnsslab",
    "mathtext.fontset": "dejavusans",
})


def save(fig, name: str) -> None:
    """Write ``theory/figures/<name>.svg`` with coordinates rounded to 0.1 points."""
    path = Path(__file__).parent / f"{name}.svg"
    fig.savefig(path, bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)
    short = lambda m: f"{float(m[0]):.1f}".rstrip("0").rstrip(".")  # noqa: E731
    text = re.sub(r'(?<= d=")[^"]*', lambda d: re.sub(r"-?\d+\.\d{2,}", short, d[0]), path.read_text(encoding="utf-8"))
    path.write_text(text, encoding="utf-8")
