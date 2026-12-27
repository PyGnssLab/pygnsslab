"""Figures of chapter 2: python theory/figures/ch02.py"""

import numpy as np
from matplotlib.patches import Arc, Circle

from pygnsslab import gtime
from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save


def scales():
    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    days = np.arange(np.datetime64("1972-01-01"), np.datetime64("2027-01-01"))
    year = 1970 + (days - np.datetime64("1970-01-01")).astype(int) / 365.2425
    ax.plot(year, gtime.tai_minus_utc(days), color=BLUE)
    ax.plot([1980.02, 2027], [19, 19], color=ORANGE)
    ax.plot([2006.0, 2027], [33, 33], color=GREEN)
    ax.plot(1980.02, 19, "o", color=ORANGE, ms=6)
    ax.plot(2006.0, 33, "o", color=GREEN, ms=6)
    ax.text(1990.5, 28.5, "TAI − UTC", color=BLUE, ha="right")
    ax.text(2008.0, 16.8, "TAI − GPS time = 19 s", color=ORANGE, ha="center")
    ax.text(2015.2, 29.9, "TAI − BeiDou time = 33 s", color=GREEN, ha="center")
    ax.annotate("", (2025.0, 37), (2025.0, 19), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.0))
    ax.text(2024.6, 25.5, "18 s", ha="right")
    ax.annotate("6 January 1980", (1980.02, 19), (1974.0, 24.0), fontsize=9, arrowprops=dict(arrowstyle="-", color=GREY))
    ax.set_xlabel("year")
    ax.set_ylabel("seconds")
    ax.set_xlim(1971, 2028)
    ax.set_ylim(8, 39.5)
    save(fig, "ch02-scales")


def sidereal():
    fig, ax = plt.subplots(figsize=(7.0, 4.0))
    ax.grid(False)
    ax.axis("off")
    ax.set_aspect("equal")
    alpha = np.radians(30.0)
    orbit, r = 6.0, 0.75
    sun = np.zeros(2)
    ax.add_patch(Circle(sun, 0.55, fc=ORANGE, ec="none"))
    ax.text(0, -0.95, "Sun", ha="center", va="top", color=ORANGE, weight="bold")
    ax.add_patch(Arc(sun, 2 * orbit, 2 * orbit, theta1=-8, theta2=50, color=GREY, lw=1.0, ls="--"))
    for k, (ang, name) in enumerate(((0.0, "day 1"), (alpha, "day 2"))):
        e = orbit * np.array([np.cos(ang), np.sin(ang)])
        ax.plot([0.55 * np.cos(ang), e[0]], [0.55 * np.sin(ang), e[1]], color=ORANGE, lw=1.0, ls=":")
        ax.add_patch(Circle(e, r, fc="#dbe9f8", ec=BLUE, lw=1.4, zorder=3))
        toward = -np.array([np.cos(ang), np.sin(ang)])
        if k == 1:
            ax.annotate("", e + 1.75 * np.array([-1.0, 0.0]), e, arrowprops=dict(arrowstyle="->", color=GREY, lw=2.0), zorder=4)
            ax.text(e[0] - 1.9, e[1] + 0.12, "after one full rotation\n(sidereal day)", ha="right", va="bottom", color=INK, fontsize=9)
            ax.add_patch(Arc(e, 2.5, 2.5, theta1=180, theta2=180 + np.degrees(alpha), color=RED, lw=1.6, zorder=5))
            ax.text(e[0] - 1.02, e[1] - 1.28, "still to turn", ha="center", va="top", color=RED, fontsize=9)
        ax.annotate("", e + 1.75 * toward, e, arrowprops=dict(arrowstyle="->", color=BLUE, lw=2.0), zorder=4)
        ax.text(e[0] + 0.95, e[1], f"Earth, {name}", va="center")
    ax.text(orbit - 1.2, -0.25, "noon", color=BLUE, ha="center", va="top", fontsize=9)
    ax.text(2.0, 0.62, "motion around the Sun", color=RED, fontsize=9, ha="left", va="center")
    ax.add_patch(Arc(sun, 3.2, 3.2, theta1=0, theta2=np.degrees(alpha), color=RED, lw=1.6))
    ax.set_xlim(-1.2, 9.6)
    ax.set_ylim(-1.7, 4.9)
    save(fig, "ch02-sidereal")


def relativity():
    c, gm, radius = 299792458.0, 3.986004418e14, 6371000.0
    h = np.linspace(200.0, 40000.0, 800)
    r = radius + 1e3 * h
    ground = (7.2921151467e-5 * 6378137.0) ** 2 / (2 * c * c)
    slow = 86400e6 * (ground - gm / r / (2 * c * c))
    fast = 86400e6 * gm / (c * c) * (1 / radius - 1 / r)
    fig, ax = plt.subplots(figsize=(7.0, 3.9))
    ax.axhline(0, color=GREY, lw=1.0)
    ax.plot(h, fast, color=ORANGE)
    ax.plot(h, slow, color=GREEN)
    ax.plot(h, fast + slow, color=BLUE, lw=2.4)
    ax.text(30000, 53.5, "gravity", color=ORANGE, ha="center")
    ax.text(30000, -11.0, "velocity", color=GREEN, ha="center")
    ax.text(30000, 37.0, "sum", color=BLUE, ha="center", weight="bold")
    for name, x, tx, ty, ha in (("space station", 400.0, 1300.0, -31.0, "left"), ("GPS", 20189.0, 20189.0, 33.6, "center"),
                                ("Galileo", 23229.0, 23900.0, 36.0, "center"), ("geostationary", 35793.0, 35793.0, 41.6, "center")):
        ax.plot(x, np.interp(x, h, fast + slow), "o", color=BLUE, ms=6)
        ax.text(tx, ty, name, fontsize=9, ha=ha, va="center")
    ax.set_xlabel("height of the orbit [km]")
    ax.set_ylabel("clock gains [µs per day]")
    ax.set_xlim(0, 40500)
    ax.set_ylim(-35, 60)
    save(fig, "ch02-relativity")


scales()
sidereal()
relativity()
