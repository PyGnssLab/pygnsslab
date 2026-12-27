"""Figures of chapter 22 (adjustment of networks).

The figure of the measured network reads ``studies/baselines/results/network.txt``.
"""

import re
from pathlib import Path

import numpy as np
from style import BLUE, GREEN, GREY, INK, ORANGE, plt, save


def outline(c, k):
    """Points of the error ellipse of a covariance matrix (east, north)."""
    w, v = np.linalg.eigh(c)
    a = np.linspace(0, 2 * np.pi, 200)
    return (v * np.sqrt(w)) @ np.array([np.cos(a), np.sin(a)]) * k, v[:, 1] * np.sqrt(w[1]) * k


def datum():
    xy = {"A": (0, 0), "B": (9, 2), "C": (4, 8), "D": (13, 9), "E": (-5, 6)}
    lines = ["AB", "AC", "BD", "CD", "CE", "AE", "BC"]
    names = list(xy)
    n = len(names)
    normal = np.zeros((2 * n, 2 * n))
    for a, b in lines:
        i, j = 2 * names.index(a), 2 * names.index(b)
        d = np.subtract(xy[b], xy[a])
        u = d / np.linalg.norm(d)
        # errors along the line are smaller than across; both grow with the length
        s = 1.0 + 0.10 * np.linalg.norm(d)
        w = np.linalg.inv(s ** 2 * (np.eye(2) + 1.5 * (np.eye(2) - np.outer(u, u))))
        for p, sp in ((i, -1), (j, 1)):
            for r, sr in ((i, -1), (j, 1)):
                normal[p:p + 2, r:r + 2] += sp * sr * w
    g = np.tile(np.eye(2), n) / np.sqrt(n)
    free = np.linalg.inv(normal + g.T @ g) - g.T @ g
    fixed = np.zeros_like(free)
    fixed[2:, 2:] = np.linalg.inv(normal[2:, 2:])
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.9), sharey=True)
    for ax, q, title in zip(axes, (fixed, free), ("A held fixed", "free network")):
        for a, b in lines:
            ax.plot(*zip(xy[a], xy[b]), color=GREY, lw=1.0, zorder=1)
        for i, name in enumerate(names):
            c = q[2 * i:2 * i + 2, 2 * i:2 * i + 2]
            if np.trace(c) > 1e-9:
                e, _ = outline(c, 2.448 * 0.42)
                ax.fill(xy[name][0] + e[0], xy[name][1] + e[1], fc=BLUE, alpha=0.18, ec="none", zorder=2)
                ax.plot(xy[name][0] + e[0], xy[name][1] + e[1], color=BLUE, lw=1.4, zorder=3)
            held = title.startswith("A") and name == "A"
            ax.plot(*xy[name], "^" if held else "o", color=ORANGE if held else INK, ms=9 if held else 4.5, zorder=4)
            dx, dy = {"A": (-1.6, -1.6), "B": (2.2, 0.0), "C": (0.3, 2.5), "D": (2.7, 0.6), "E": (-2.4, 0.4)}[name]
            ax.text(xy[name][0] + dx, xy[name][1] + dy, name, fontweight="bold", ha="center", va="center", zorder=5)
        ax.set_aspect("equal")
        ax.set_xlabel("east [km]")
        ax.text(-8.0, 12.4, title, va="center")
        ax.set_xlim(-8.5, 16.5)
        ax.set_ylim(-3, 13.2)
    axes[0].set_ylabel("north [km]")
    fig.tight_layout()
    save(fig, "ch22-datum")


def ellipse():
    c = np.array([[9.0, 9.0], [9.0, 25.0]])
    rng = np.random.default_rng(2)
    p = np.linalg.cholesky(c) @ rng.normal(size=(2, 1000))
    fig, ax = plt.subplots(figsize=(5.2, 5.2))
    ax.plot(*p, ".", color=GREY, ms=3)
    for k, color in ((1.0, ORANGE), (2.448, BLUE)):
        e, axis = outline(c, k)
        ax.plot(*e, color=color)
    ax.plot([-axis[0], axis[0]], [-axis[1], axis[1]], color=INK, lw=1, ls="--")
    box = dict(fc="white", ec="none", pad=1.0)
    ax.annotate("standard ellipse, 39 %", (2.2, -0.2), (1.2, -13.5), color=ORANGE, bbox=box, arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.8))
    ax.annotate("95 % ellipse", (-6.7, -1.0), (-15.0, 5.0), color=BLUE, bbox=box, arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.8))
    ax.set_xlabel("error in east [mm]")
    ax.set_ylabel("error in north [mm]")
    ax.set_aspect("equal")
    ax.set_xlim(-17, 17)
    ax.set_ylim(-17, 17)
    save(fig, "ch22-ellipse")


def measured():
    text = (Path(__file__).resolve().parents[2] / "studies/baselines/results/network.txt").read_text(encoding="utf-8")
    first = text.split("the same with one baseline falsified")[0]
    rows = re.findall(r"^  (\w{4})  minus EPN: E +(\S+)  N +(\S+)  U +(\S+) mm +sigma +(\S+) +(\S+) +(\S+)", first, flags=re.M)
    fig, axes = plt.subplots(1, 3, figsize=(8.4, 3.0))
    for c, (ax, title, limit) in enumerate(zip(axes, ("east", "north", "up"), (2.6, 2.6, 13))):
        d, s = np.array([float(r[1 + c]) for r in rows]), np.array([float(r[4 + c]) for r in rows])
        y = np.arange(len(rows))[::-1]
        ax.axvline(0, color=INK, lw=0.9)
        ax.errorbar(d, y, xerr=s, fmt="o", color=(BLUE, GREEN, ORANGE)[c], ms=5, capsize=3, lw=1.4)
        ax.set_yticks(y, [r[0] for r in rows] if c == 0 else [""] * len(rows))
        ax.set_ylim(-0.7, 4.7)
        ax.set_xlim(-limit, limit)
        ax.set_xlabel(f"{title} [mm]")
        ax.grid(axis="y", visible=False)
    fig.tight_layout()
    save(fig, "ch22-measured")


if __name__ == "__main__":
    datum()
    ellipse()
    measured()
