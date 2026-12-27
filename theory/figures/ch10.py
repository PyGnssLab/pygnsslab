"""Figures of chapter 10 (ionosphere)."""

from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from style import BLUE, GREY, INK, ORANGE, RED, plt, save

DATA = Path(__file__).resolve().parents[2] / "tests" / "data"
KAPPA = 40.3082


def chapman():
    h = np.linspace(150, 900, 600)
    z = (h - 350) / 60
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    for chi, color, pos in ((0, ORANGE, (1.02, 372)), (70, BLUE, (0.64, 455))):
        n = np.exp(0.5 * (1 - z - np.exp(-z) / np.cos(np.radians(chi))))
        ax.fill_betweenx(h, 0, n, color=color, alpha=0.15, lw=0)
        ax.plot(n, h, color=color)
        k = n.argmax()
        ax.plot(n[k], h[k], "o", color=color, ms=5)
        ax.text(*pos, "Sun in the zenith" if chi == 0 else "Sun 70° from the zenith", color=color, fontsize=9.5)
    ax.set_xlim(0, 1.45)
    ax.set_ylim(150, 900)
    ax.set_xlabel("electron density [$10^{12}$ per m³]")
    ax.set_ylabel("height [km]")
    ax.text(0.33, 640, "long tail: loss is slow\nin the thin air", fontsize=9, color=INK)
    ax.text(0.82, 225, "steep lower side:\nradiation is absorbed", fontsize=9, color=INK)
    save(fig, "ch10-chapman")


def wave_group():
    f = 1 + np.linspace(-0.12, 0.12, 401)
    w = np.exp(-((f - 1) / 0.05) ** 2)
    w /= w.sum()
    kn, way = 0.01, 200.0
    t = np.linspace(-14, 14, 6000)
    vac = (w[:, None] * np.cos(2 * np.pi * f[:, None] * t)).sum(axis=0)
    env0 = np.abs((w[:, None] * np.exp(2j * np.pi * f[:, None] * t)).sum(axis=0))
    ph = 2 * np.pi * (f[:, None] * (t + way) - (f * np.sqrt(1 - 2 * kn / f ** 2))[:, None] * way)
    sig = w @ np.exp(1j * ph)
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 3.9), sharex=True)
    for ax, y, env, color, name in ((axes[0], vac, env0, GREY, "vacuum"), (axes[1], sig.real, np.abs(sig), BLUE, "plasma")):
        ax.plot(t, y, color=color, lw=1.1)
        ax.plot(t, env, color=ORANGE, lw=1.6)
        ax.plot(t, -env, color=ORANGE, lw=1.6)
        ax.set_yticks([])
        ax.set_ylim(-1.75, 1.35)
        ax.grid(False)
        ax.spines["left"].set_visible(False)
        ax.text(-13.8, 0.85, name, color=color, fontsize=11)
        ax.axvline(0, color=INK, lw=0.9, ls="--")
    centre = t[np.abs(sig).argmax()]
    crest = way * (np.sqrt(1 - 2 * kn) - 1)
    axes[0].plot(0, 1.0, "o", color=RED, ms=6)
    k = np.argmin(np.abs(t - crest))
    axes[1].plot(crest, sig.real[k], "o", color=RED, ms=6)
    for x, color, text, ha in ((centre, ORANGE, "code: late", "left"), (crest, RED, "phase: early", "right")):
        axes[1].annotate("", (x, -1.35), (0, -1.35), arrowprops=dict(arrowstyle="-|>", color=color, lw=1.6))
        axes[1].text(x + (0.25 if ha == "left" else -0.25), -1.35, text, color=color, ha=ha, va="center", fontsize=9.5)
    axes[1].set_xlabel("time relative to the arrival in vacuum [periods of the carrier]")
    save(fig, "ch10-wave-group")


def single_layer():
    fig, ax = plt.subplots(figsize=(7.0, 4.0))
    R, L = 6.0, 7.7
    c = np.array([0.0, 0.0])
    ang = np.radians(np.linspace(40, 104, 200))
    ax.plot(R * np.cos(ang), R * np.sin(ang), color=INK, lw=1.8)
    ax.plot(L * np.cos(ang), L * np.sin(ang), color=BLUE, lw=5, alpha=0.35, solid_capstyle="butt")
    ax.plot(L * np.cos(ang), L * np.sin(ang), color=BLUE, lw=1)
    rec = np.array([0.0, R])
    el = np.radians(24)
    d = np.array([np.cos(el), np.sin(el)])
    s = -(rec @ d) + np.sqrt((rec @ d) ** 2 - R ** 2 + L ** 2)
    p = rec + s * d
    sat = p + 2.2 * d
    ax.plot(*np.stack([rec, sat]).T, color=ORANGE)
    ax.annotate("", sat, sat - 0.4 * d, arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=1.8))
    ax.text(*(sat + [0.1, 0.0]), "to the satellite", color=ORANGE, va="center", fontsize=9.5)
    u = p / np.linalg.norm(p)
    low = 3.3
    ax.plot([0, 0], [low, R + 2.6], color=GREY, lw=1, ls="--")
    ax.plot(*np.stack([u * low, u * (L + 1.6)]).T, color=GREY, lw=1, ls="--")
    psi = np.degrees(np.arctan2(p[0], p[1]))

    def arc(centre, r, a0, a1, text, rt, color=RED):
        a = np.radians(np.linspace(a0, a1, 40))
        ax.plot(centre[0] + r * np.cos(a), centre[1] + r * np.sin(a), color=color, lw=1.4)
        m = np.radians((a0 + a1) / 2)
        ax.text(centre[0] + rt * np.cos(m), centre[1] + rt * np.sin(m), text, color=color, ha="center", va="center", fontsize=11)

    arc(rec, 0.8, np.degrees(el), 90, "z", 1.05)
    arc(p, 0.8, np.degrees(el), 90 - psi, "z′", 1.08)
    arc(c, 4.0, 90 - psi, 90, "ψ", 4.27)
    ax.plot(*rec, "o", color=INK, ms=6)
    ax.plot(*p, "o", color=BLUE, ms=7)
    ax.text(-0.15, R - 0.38, "receiver", ha="right", fontsize=9.5)
    ax.text(p[0] + 0.6, p[1] - 0.05, "pierce point", color=BLUE, fontsize=9.5)
    ax.text(-0.12, 3.35, "to the centre of the Earth", ha="right", color=GREY, fontsize=9)
    ax.annotate("", (-0.9, np.sqrt(L ** 2 - 0.81)), (-0.9, np.sqrt(R ** 2 - 0.81)), arrowprops=dict(arrowstyle="<->", color=INK, lw=1))
    ax.text(-1.02, 6.75, "$H_I$", ha="right", fontsize=11)
    ax.text(4.75, 6.25, "thin layer", color=BLUE, fontsize=9.5)
    ax.text(4.0, 4.7, "surface of the Earth", color=INK, fontsize=9.5)
    ax.set_aspect("equal")
    ax.set_xlim(-2.2, 6.6)
    ax.set_ylim(3.1, 9.4)
    ax.axis("off")
    save(fig, "ch10-single-layer")


def _maps():
    from pygnsslab import io

    return io.read_ionex(DATA / "COD0OPSFIN_20241000000_GIM_sample.INX.gz")


def world_map():
    from pygnsslab.models.geomagnetic import MagneticField

    maps = _maps()
    field = MagneticField("2024-04-09")
    lon = np.arange(-180, 181, 5.0)
    equator = []
    for lo in lon:
        la = np.radians(np.linspace(-20, 20, 161))
        u = np.column_stack([np.cos(la) * np.cos(np.radians(lo)), np.cos(la) * np.sin(np.radians(lo)), np.sin(la)])
        equator.append(np.degrees(np.interp(0.0, -np.sum(field(6821e3 * u) * u, axis=1), la)))
    fig, ax = plt.subplots(figsize=(7.4, 3.9))
    cmap = LinearSegmentedColormap.from_list("b", ["#f3f7fc", "#a9c9ef", BLUE, "#173f73"])
    im = ax.contourf(maps.lons, maps.lats, maps.tec[1], levels=np.arange(0, 111, 10), cmap=cmap)
    ax.plot(lon, equator, color="white", lw=1.8)
    ax.text(38, 12.5, "magnetic equator", color=INK, fontsize=9)
    noon = 165.0
    ax.axvline(noon, color=ORANGE, lw=1.4, ls="--")
    ax.text(noon - 3, 74, "noon", color=ORANGE, ha="right", fontsize=9.5)
    ax.axvline(noon - 180, color=INK, lw=1.0, ls="--")
    ax.text(noon - 183, 74, "midnight", color=INK, ha="right", fontsize=9.5)
    ax.set_xticks(np.arange(-180, 181, 60), ["180°", "120° W", "60° W", "0°", "60° E", "120° E", "180°"])
    ax.set_yticks(np.arange(-60, 61, 30), ["60° S", "30° S", "0°", "30° N", "60° N"])
    ax.set_ylim(-87.5, 87.5)
    ax.grid(False)
    bar = fig.colorbar(im, ax=ax, pad=0.02, shrink=0.95)
    bar.set_label("VTEC [TECU]")
    bar.outline.set_visible(False)
    save(fig, "ch10-map")


def klobuchar_day():
    from pygnsslab.models.ionosphere import klobuchar

    maps = _maps()
    alpha = [2.142e-08, 1.490e-08, -1.192e-07, -5.960e-08]
    beta = [1.208e+05, 3.277e+04, -2.621e+05, 1.311e+05]
    lat = np.radians(21.3)
    local = np.linspace(0, 24, 289)
    lon = (local - 1.0) * 15
    t = maps.epochs[1]
    k = [float(klobuchar(t, lat, np.radians((v + 180) % 360 - 180), 0.0, np.pi / 2, alpha, beta)) for v in lon]
    g = 0.16240 * np.array([float(maps.vtec(t, lat, np.radians((v + 180) % 360 - 180))) for v in lon])
    fig, ax = plt.subplots(figsize=(7.0, 3.5))
    ax.plot(local, g, color=BLUE)
    ax.plot(local, k, color=ORANGE)
    ax.text(15.2, 13.6, "global map", color=BLUE)
    ax.text(12.2, 6.0, "Klobuchar", color=ORANGE)
    ax.text(0.3, 0.55, "night value 5 ns = 1.5 m", color=ORANGE, fontsize=9)
    ax.set_xlim(0, 24)
    ax.set_ylim(0, 16)
    ax.set_xticks(range(0, 25, 3))
    ax.set_xlabel("local time [h]")
    ax.set_ylabel("vertical delay on L1 [m]")
    save(fig, "ch10-klobuchar")


if __name__ == "__main__":
    chapman()
    wave_group()
    single_layer()
    world_map()
    klobuchar_day()
