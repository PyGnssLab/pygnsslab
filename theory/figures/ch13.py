"""Figures of chapter 13."""

import numpy as np
from style import BLUE, GREEN, GREY, INK, ORANGE, plt, save

OMEGA = 7.2921151467e-5


def satellites(t, planes=6, per_plane=4, a=26.56e6, inc=np.radians(55.0)):
    i, j = np.divmod(np.arange(planes * per_plane), per_plane)
    node = 2 * np.pi * i / planes - OMEGA * t
    u = 2 * np.pi * (j / per_plane + i / (planes * per_plane)) + np.sqrt(3.986004418e14 / a**3) * t
    return a * np.column_stack([np.cos(node) * np.cos(u) - np.sin(node) * np.sin(u) * np.cos(inc),
                                np.sin(node) * np.cos(u) + np.cos(node) * np.sin(u) * np.cos(inc), np.sin(u) * np.sin(inc)])


def station(lat, lon, h):
    e2, sl, cl, so, co = 6.69437999014e-3, np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    n = 6378137.0 / np.sqrt(1 - e2 * sl**2)
    xyz = np.array([(n + h) * cl * co, (n + h) * cl * so, (n * (1 - e2) + h) * sl])
    return xyz, np.array([[-so, co, 0], [-sl * co, -sl * so, cl], [cl * co, cl * so, sl]])


def geometry():
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.7))
    for ax, angles, label in ((axes[0], (45.0, 135.0), "good geometry"), (axes[1], (78.0, 102.0), "bad geometry")):
        x = np.linspace(-1.6, 1.6, 601)
        X, Y = np.meshgrid(x, np.linspace(-1.6, 2.6, 801))
        inside = np.ones_like(X, bool)
        for a, colour, k in zip(np.radians(angles), (BLUE, ORANGE), (1, 2)):
            u = np.array([np.cos(a), np.sin(a)])
            band = np.abs(X * u[0] + Y * u[1]) < 0.17
            inside &= band
            ax.contourf(X, Y, band.astype(float), levels=[0.5, 1.5], colors=[colour], alpha=0.28)
            s = u * 2.3
            ax.annotate("", xy=s * 0.9, xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=colour, lw=1.4))
            ax.plot(*s, marker="s", ms=8, color=colour)
            ax.text(s[0] + (0.14 if s[0] > 0 else -0.14), s[1], f"satellite {k}", ha="left" if s[0] > 0 else "right", va="center", color=colour, fontsize=9)
        ax.contourf(X, Y, inside.astype(float), levels=[0.5, 1.5], colors=[INK], alpha=0.85)
        ax.set_aspect("equal")
        ax.set_xlim(-2.9, 2.9)
        ax.set_ylim(-1.75, 2.75)
        ax.axis("off")
        ax.text(0, -1.72, label, ha="center", va="bottom", fontsize=10)
    fig.tight_layout()
    save(fig, "ch13-geometry")


def sky_dop():
    xyz, enu = station(np.radians(47.0), np.radians(8.0), 500.0)
    t = np.arange(0, 86164, 120.0)
    pos = np.array([satellites(v) for v in t])
    d = (pos - xyz) @ enu.T
    u = d / np.linalg.norm(d, axis=2)[:, :, None]
    el, az = np.degrees(np.arcsin(u[:, :, 2])), np.arctan2(u[:, :, 0], u[:, :, 1])
    fig = plt.figure(figsize=(8.2, 3.7))
    ax = fig.add_axes([0.02, 0.06, 0.40, 0.86], projection="polar")
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    for k in range(u.shape[1]):
        r = np.where(el[:, k] > 0, 90 - el[:, k], np.nan)
        a = az[:, k].copy()
        ax.plot(a, r, color=BLUE, lw=1.0)
    ax.set_rlim(0, 90)
    ax.set_rticks([30, 60, 80])
    ax.set_yticklabels([])
    for r, name in ((30, "60°"), (60, "30°"), (80, "10°")):
        ax.text(np.radians(180), r, name, fontsize=7.5, color=INK, ha="center", va="center", bbox=dict(fc="white", ec="none", pad=0.6))
    ax.set_xticks(np.radians([0, 90, 180, 270]))
    ax.set_xticklabels(["N", "E", "S", "W"])
    ax2 = fig.add_axes([0.53, 0.15, 0.45, 0.76])
    for mask, colour in ((10, BLUE), (30, ORANGE)):
        p = []
        for k in range(t.size):
            v = u[k][el[k] > mask]
            if len(v) < 4:
                p.append(np.nan)
                continue
            a = np.column_stack([-v, np.ones(len(v))])
            q = np.sqrt(np.trace(np.linalg.inv(a.T @ a)[:3, :3]))
            p.append(q if q < 12 else np.nan)
        ax2.plot(t / 3600, p, color=colour)
    ax2.set_ylim(0, 14)
    ax2.set_xlim(0, 24)
    ax2.set_xticks(range(0, 25, 4))
    ax2.set_xlabel("time [h]")
    ax2.set_ylabel("PDOP")
    ax2.text(0.4, 0.55, "elevation mask 10°", color=BLUE, fontsize=9)
    ax2.text(0.4, 12.8, "elevation mask 30° (gaps: above 12 or no solution)", color=ORANGE, fontsize=9)
    save(fig, "ch13-sky-dop")


def range_rate():
    fig, (ax, b) = plt.subplots(2, 1, figsize=(7.0, 4.2), sharex=True, gridspec_kw=dict(height_ratios=[1, 1.5]))
    xyz, enu = station(np.radians(47.0), np.radians(8.0), 500.0)
    t = np.arange(0, 86164, 60.0)
    pos = np.array([satellites(v) for v in t])
    d = (pos - xyz) @ enu.T
    rho = np.linalg.norm(d, axis=2)
    el = np.degrees(np.arcsin(d[:, :, 2] / rho))
    middle = el[300:-300]
    top, k = np.unravel_index(np.argmax(middle), middle.shape)
    top += 300
    first, end = top, top
    while el[first - 1, k] > 0:
        first -= 1
    while el[end, k] > 0:
        end += 1
    s = slice(first, end)
    h = (t[s] - t[first]) / 3600
    ax.plot(h, el[s, k], color=GREEN)
    ax.set_ylabel("elevation [°]")
    ax.set_ylim(0, 95)
    ax.set_yticks([0, 30, 60, 90])
    b.axhline(0, color=GREY, lw=1.0)
    b.plot(h, np.gradient(rho[:, k], t)[s], color=BLUE)
    b.set_ylabel("range rate [m/s]")
    b.set_xlabel("time since the satellite rose [h]")
    b.set_xlim(0, h[-1])
    b.text(0.25, 60, "approaching:\npositive Doppler shift", color=INK, fontsize=9)
    b.text(h[-1] - 0.15, -250, "receding:\nnegative Doppler shift", color=INK, fontsize=9, ha="right")
    fig.tight_layout()
    save(fig, "ch13-range-rate")


geometry()
sky_dop()
range_rate()
