"""Figures of chapter 12 (tides).  Uses the functions of the examples in the chapter."""

import contextlib
import io
import re
from pathlib import Path

import numpy as np

from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save

ROOT = Path(__file__).resolve().parents[2]


def chapter():
    """Namespace of the examples of the chapter."""
    import os

    text = (ROOT / "theory" / "12-tides.md").read_text(encoding="utf-8")
    ns = {}
    here = os.getcwd()
    os.chdir(ROOT)
    with contextlib.redirect_stdout(io.StringIO()):
        for code in re.findall(r"```python\n(.*?)```", text, flags=re.S):
            exec(code, ns)
    os.chdir(here)
    return ns


def forces():
    fig, ax = plt.subplots(figsize=(6.6, 3.6))
    th = np.linspace(0, 2 * np.pi, 300)
    ax.fill(np.cos(th), np.sin(th), color="#e6ebf0", lw=0)
    ax.plot(np.cos(th), np.sin(th), color=GREY, lw=1.2)
    # surface of equal potential, exaggerated
    r = 1 + 0.16 * (1.5 * np.cos(th) ** 2 - 0.5)
    ax.plot(r * np.cos(th), r * np.sin(th), color=BLUE, lw=1.4, ls="--")
    for a in np.radians(np.arange(0, 360, 15)):
        p = np.array([np.cos(a), np.sin(a)])
        # exact difference of the attractions for a body at 60 radii
        body = np.array([60.0, 0.0])
        d = (body - p) / np.linalg.norm(body - p) ** 3 - body / 60.0 ** 3
        d = d * 60.0 ** 3 * 0.26
        ax.annotate("", p + d, p, arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.5, shrinkA=0, shrinkB=0, mutation_scale=10))
    ax.annotate("", (2.75, 0), (1.85, 0), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.2))
    ax.text(2.3, 0.12, "to the Moon", ha="center", fontsize=9.5)
    ax.text(0, 0, "Earth", ha="center", va="center", color=INK)
    ax.text(-1.15, 0.98, "surface of a fluid Earth\n(exaggerated)", color=BLUE, fontsize=9, ha="right")
    ax.set_aspect("equal")
    ax.set_xlim(-2.9, 2.9)
    ax.set_ylim(-1.35, 1.35)
    ax.axis("off")
    save(fig, "ch12-forces")


def day(ns):
    fig, (a, b) = plt.subplots(2, 1, figsize=(7.2, 5.2), gridspec_kw={"height_ratios": [1, 1.1]})
    t = np.arange(0, 16, 1 / 48)
    up = 1e3 * ns["solid_tide"](ns["station"], ns["start"] + t) @ ns["frame"][2]
    a.plot(t, up, color=BLUE, lw=1.3)
    m = up.reshape(-1, 48).mean(axis=1)
    a.plot(np.arange(16) + 0.5, m, "o", color=ORANGE, ms=4)
    a.set_xlim(0, 16)
    a.set_ylim(-250, 295)
    a.set_xticks(range(0, 17, 2))
    a.set_xlabel("days since 2024-04-09 0 h")
    a.set_ylabel("height [mm]")
    a.text(0.1, 248, "new moon: spring tide", fontsize=9)
    a.text(6.6, 248, "half moon: neap tide", fontsize=9, ha="center")
    a.text(15.9, 248, "full moon", fontsize=9, ha="right")
    a.text(6.6, -235, "dots: daily means", color=ORANGE, fontsize=9, ha="center")
    h, enu = ns["hours"], ns["enu"]
    for k, color, name, pos in ((2, BLUE, "up", (13.4, 150)), (0, ORANGE, "east", (6.4, 66)), (1, GREEN, "north", (18.2, 14))):
        b.plot(h, enu[:, k], color=color)
        b.text(*pos, name, color=color, fontsize=10)
    b.axhline(0, color=GREY, lw=0.8)
    b.set_xlim(0, 24)
    b.set_xticks(range(0, 25, 3))
    b.set_xlabel("hour of 2024-04-09")
    b.set_ylabel("displacement [mm]")
    fig.tight_layout()
    save(fig, "ch12-day")


def loading(ns):
    f = ns["ocean_loading"]
    d0 = np.datetime64("2024-04-01")
    t = np.arange(0, 30, 1 / 48)
    y = np.array([f(d0 + np.timedelta64(int(v), "D"), 86400 * (v % 1), ns["A"], ns["PHI"]) for v in t])
    fig, ax = plt.subplots(figsize=(7.2, 3.0))
    ax.plot(t, y, color=BLUE, lw=0.9)
    ax.plot(np.arange(30) + 0.5, y.reshape(-1, 48).mean(axis=1), "o", color=ORANGE, ms=4)
    ax.set_xlim(0, 30)
    ax.set_xlabel("days")
    ax.set_ylabel("height [mm]")
    save(fig, "ch12-loading")


def latitude():
    """Largest vertical amplitude of the three groups of (12.11), Moon and Sun together."""
    phi = np.radians(np.linspace(0, 90, 181))
    size = 1e3 * 0.6078 * (0.358 + 0.165)
    eps = np.radians(23.44)
    p2 = lambda s: 1.5 * s ** 2 - 0.5
    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    deg = np.degrees(phi)
    ax.plot(deg, size * 0.75 * np.cos(phi) ** 2, color=BLUE)
    ax.plot(deg, size * 0.75 * np.sin(2 * phi) * np.sin(2 * eps), color=ORANGE)
    low, high = size * p2(np.sin(phi)) * p2(0.0), size * p2(np.sin(phi)) * p2(np.sin(eps))
    ax.fill_between(deg, low, high, color=GREEN, alpha=0.3, lw=0)
    ax.plot(deg, low, color=GREEN, lw=1.2)
    ax.plot(deg, high, color=GREEN, lw=1.2)
    ax.axhline(0, color=GREY, lw=0.8)
    ax.text(17, 225, "twice a day, bodies above the equator", color=BLUE, fontsize=9.5)
    ax.text(55, 168, "once a day, declination 23.4°", color=ORANGE, fontsize=9.5)
    ax.text(57, -28, "long periods, range of the slow change", color=GREEN, fontsize=9.5)
    ax.set_xlim(0, 90)
    ax.set_xticks(range(0, 91, 15), [f"{v}°" for v in range(0, 91, 15)])
    ax.set_xlabel("latitude")
    ax.set_ylabel("height [mm]")
    save(fig, "ch12-latitude")


if __name__ == "__main__":
    forces()
    names = chapter()
    day(names)
    loading(names)
    latitude()
