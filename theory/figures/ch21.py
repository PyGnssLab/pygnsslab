"""Figures of chapter 21 (network RTK); the simulation is that of section 21.8."""

import re
from pathlib import Path

import numpy as np
from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save

# the functions of the chapter: the first two examples, without what they print
TEXT = (Path(__file__).parents[1] / "21-network-rtk.md").read_text(encoding="utf-8")
CODE = [re.sub(r"\n(for name, w in weights|e, corrections, own, right = epoch).*", "\n", b, flags=re.S) for b in re.findall(r"```python\n(.*?)```", TEXT, flags=re.S)[:2]]
ns: dict = {}
for block in CODE:
    exec(block, ns)
stations, rover, weights = ns["stations"], ns["rover"], ns["weights"]
STYLE = {"nothing": (GREY, "no correction"), "linear combination": (ORANGE, "linear combination"), "plane": (BLUE, "plane"), "triangle": (GREEN, "triangle")}


def weight_maps():
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 3.1), sharey=True)
    for ax, name in zip(axes, ("linear combination", "plane", "triangle")):
        w = np.append(1 - weights[name].sum(), weights[name])
        hull = stations[[0, 1, 2, 0]] if name == "triangle" else stations[[0, 1, 2, 3, 0]]
        ax.plot(*hull.T, color=GREY, lw=1, zorder=1)
        ax.scatter(*stations.T, s=1500 * np.maximum(w, 0), color=BLUE, alpha=0.35, lw=0, zorder=2)
        ax.scatter(*stations.T, s=14, color=INK, zorder=3)
        ax.scatter(*rover, marker="^", s=45, color=ORANGE, zorder=4)
        for (x, y), v, label, (dx, dy) in zip(stations, w, ("master", "A", "B", "C"), ((-7, -19), (7, 7), (-4, 15), (9, -5))):
            ax.annotate(f"{label} {v:.2f}".replace("-0.00", "0.00").replace("-", "\u2212"), (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=9,
                        ha="right" if label == "master" else "left")
        ax.set(xlabel="east [km]", xlim=(-62, 80), ylim=(-62, 74), title="")
        ax.text(0.02, 0.98, STYLE[name][1], transform=ax.transAxes, va="top", color=INK, weight="bold", fontsize=9.5)
        ax.set_aspect("equal")
    axes[0].annotate("rover", rover, xytext=(-3, 9), textcoords="offset points", color=ORANGE, ha="right", fontsize=9)
    axes[0].set_ylabel("north [km]")
    fig.tight_layout(w_pad=0.6)
    save(fig, "ch21-weights")


def interpolation():
    x = np.linspace(-40, 320, 800)
    field = lambda x: 25 + 0.12 * x + 50 * np.sin(2 * np.pi * (x + 15) / 200)  # noqa: E731
    fig, ax = plt.subplots()
    ax.plot(x, field(x), color=BLUE, lw=2.4)
    for spacing, color, marker in ((100, ORANGE, "s"), (50, GREEN, "o")):
        s = np.arange(0, 201, spacing)
        ax.plot(s, field(s), marker + "-", color=color, lw=1.5, ms=6)
    s = np.array([100, 200])
    slope = np.diff(field(s))[0] / 100
    far = x > 200
    ax.plot(x[far], field(200) + slope * (x[far] - 200), color=ORANGE, ls="--", lw=1.5)
    ax.annotate("true error", (-20, field(-20)), xytext=(8, -12), textcoords="offset points", color=BLUE)
    ax.annotate("stations 50 km apart", (62, field(62)), xytext=(8, 12), textcoords="offset points", color=GREEN)
    ax.annotate("100 km apart", (166, field(100) + 0.66 * (field(200) - field(100))), xytext=(-2, 9), textcoords="offset points", color=ORANGE, ha="right")
    ax.annotate("extrapolated", (275, field(200) + slope * 75), xytext=(-6, 8), textcoords="offset points", color=ORANGE, ha="right")
    ax.axvspan(200, 320, color="#f3f5f7", zorder=0)
    ax.text(260, -39, "outside the network", color=GREY, ha="center")
    ax.set(xlabel="distance along the line [km]", ylabel="ionospheric error on L1 [mm]", xlim=(-40, 320), ylim=(-45, 145))
    save(fig, "ch21-interpolation")


def remaining():
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(7.4, 3.3))
    for ax, (label, wave) in zip(axes, (("quiet ionosphere", 0.005), ("active ionosphere", 0.06))):
        rng = np.random.default_rng(21)
        left = {k: [] for k in weights}
        for _ in range(300):
            _, corrections, own, _ = ns["epoch"](rng, wave)
            for name, w in weights.items():
                left[name].append(own[:, 0] - w @ corrections[..., 0])
        for name, v in left.items():
            v = np.sort(1e3 * np.abs(np.array(v).ravel()))
            ax.plot(v, 100 * np.arange(1, v.size + 1) / v.size, color=STYLE[name][0], ls="--" if name == "triangle" else "-", lw=1.8, label=STYLE[name][1])
        ax.axvline(250 * ns["lam"][0], color=RED, ls="--", lw=1.1)
        ax.text(0.0, 1.03, label, transform=ax.transAxes, color=INK, weight="bold", fontsize=9.5)
        ax.set(xlabel="error of the double difference [mm]", xlim=(0, 100), ylim=(0, 102))
    axes[0].set_ylabel("share of all double differences [%]")
    axes[0].legend(loc="lower right", bbox_to_anchor=(1.04, 0.08), fontsize=9, handlelength=1.1, handletextpad=0.5)
    axes[1].text(49, 8, "quarter of a\nwavelength", color=RED, fontsize=9)
    fig.tight_layout()
    save(fig, "ch21-remaining")


if __name__ == "__main__":
    weight_maps()
    interpolation()
    remaining()
