"""Figures of chapter 9 (troposphere)."""

import numpy as np

from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save

K1, K2P, K3, RD, EARTH = 77.604, 16.52, 377600.0, 287.05, 6371e3


def atmosphere():
    h = np.concatenate([np.arange(0, 12000, 100.0), np.arange(12000, 100001, 500.0)])
    t = np.maximum(288.15 - 0.0065 * h, 216.65)
    f = 9.8062 * (1 - 3.1e-7 * h) / (RD * t)
    p = 1013.25 * np.exp(-np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(h))]))
    e = 8.5 * (p / p[0]) ** 4
    return h, K1 * p / t, K2P * e / t + K3 * e / t ** 2


def fraction(s, a, b, c):
    return (1 + a / (1 + b / (1 + c))) / (s + a / (s + b / (s + c)))


def refractivity():
    h, hyd, wet = atmosphere()
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.5), sharey=True)
    for ax, n, color, half, name in ((axes[0], hyd, BLUE, 5.49, "hydrostatic"), (axes[1], wet, ORANGE, 1.51, "wet")):
        ax.fill_betweenx(h / 1e3, 0, n, color=color, alpha=0.18, lw=0)
        ax.plot(n, h / 1e3, color=color)
        ax.set_xlabel(f"{name} refractivity N")
        ax.set_xlim(0, None)
        ax.set_ylim(0, 25)
        ax.plot([0, np.interp(half * 1e3, h, n)], [half, half], color=INK, lw=1, ls="--")
    axes[0].set_ylabel("height [km]")
    axes[0].text(150, 6.2, "half of the delay\nlies below 5.5 km", fontsize=9)
    axes[0].text(105, 14, "area = 2.31 m of delay", color=BLUE, fontsize=9)
    axes[1].text(24, 2.4, "half below 1.5 km", fontsize=9)
    axes[1].text(9, 10, "area = 0.087 m of delay", color=ORANGE, fontsize=9)
    fig.tight_layout()
    save(fig, "ch09-refractivity")


def slant_path():
    """Curved layers around a small Earth."""
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    radius = 6.0
    tops = [0.55, 1.1, 1.65, 2.2]
    ang = np.radians(np.linspace(38, 112, 300))
    ax.fill(np.append(radius * np.cos(ang), 0), np.append(radius * np.sin(ang), 0), color="#dfe5ea", lw=0)
    ax.plot(radius * np.cos(ang), radius * np.sin(ang), color=INK, lw=1.6)
    shades = [0.30, 0.20, 0.12, 0.06]
    low = radius
    for top, a in zip(tops, shades):
        r = radius + top
        x = np.concatenate([r * np.cos(ang), low * np.cos(ang[::-1])])
        y = np.concatenate([r * np.sin(ang), low * np.sin(ang[::-1])])
        ax.fill(x, y, color=BLUE, alpha=a, lw=0)
        ax.plot(r * np.cos(ang), r * np.sin(ang), color=BLUE, lw=0.8)
        low = r
    el = np.radians(14)
    receiver = np.array([0.0, radius])
    d = np.array([np.cos(el), np.sin(el)])
    ax.plot(*np.stack([receiver, receiver + 6.0 * d]).T, color=ORANGE)
    ax.annotate("", receiver + 6.3 * d, receiver + 5.9 * d, arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=1.8))
    ax.text(*(receiver + 5.95 * d + np.array([-0.15, 0.22])), "to the satellite", color=ORANGE, ha="right", fontsize=9)
    # tangents of the layers where the ray crosses them
    for top in (0.0, 1.1, 2.2):
        r = radius + top
        b = receiver @ d
        s = -b + np.sqrt(b * b - receiver @ receiver + r * r)
        p = receiver + s * d
        t = np.array([p[1], -p[0]]) / r
        ax.plot(*np.stack([p - 0.1 * t, p + 1.25 * t]).T, color=INK, lw=1, ls="--")
        a0 = np.degrees(np.arctan2(t[1], t[0]))
        a1 = np.degrees(el)
        arc = np.radians(np.linspace(a0, a1, 30))
        ax.plot(p[0] + 0.95 * np.cos(arc), p[1] + 0.95 * np.sin(arc), color=RED, lw=1.4)
        mid = np.radians((a0 + a1) / 2)
        ax.text(p[0] + 1.13 * np.cos(mid), p[1] + 1.13 * np.sin(mid), f"{a1 - a0:.0f}°", color=RED, fontsize=9, va="center",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.85))
    ax.plot(*receiver, "o", color=INK, ms=6)
    ax.text(-0.12, radius + 0.13, "receiver", ha="right", fontsize=9)
    ax.text(0.4, radius - 0.75, "Earth", color=GREY, fontsize=10)
    ax.text(-1.95, 7.62, "atmosphere", color=BLUE, fontsize=10, rotation=14)
    ax.set_aspect("equal")
    ax.set_xlim(-2.3, 6.6)
    ax.set_ylim(4.6, 8.5)
    ax.axis("off")
    save(fig, "ch09-slant-path")


def mapping():
    e = np.linspace(2.5, 20, 400)
    s = np.sin(np.radians(e))
    mh, mw, flat = fraction(s, 1.25e-3, 2.9e-3, 6.2e-2), fraction(s, 5.8e-4, 1.46e-3, 4.39e-2), 1 / s
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.5))
    for y, color in ((flat, GREY), (mw, ORANGE), (mh, BLUE)):
        a.plot(e, y, color=color)
    a.text(4.3, 14.6, "flat Earth, 1/sin E", color=GREY, fontsize=9)
    a.annotate("wet", (3.55, np.interp(3.55, e, mw)), (6.6, 12.4), color=ORANGE, fontsize=9, arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.8))
    a.annotate("hydrostatic", (3.4, np.interp(3.4, e, mh)), (2.7, 4.6), color=BLUE, fontsize=9, arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.8))
    a.set_ylim(0, 22)
    a.set_xlabel("elevation E [°]")
    a.set_ylabel("mapping function m(E)")
    b.semilogy(e, 2.3 * (flat - mh), color=BLUE)
    for x in (5, 10, 15):
        y = np.interp(x, e, 2.3 * (flat - mh))
        b.plot(x, y, "o", color=BLUE, ms=5)
        b.text(x + 0.5, y * 1.12, f"{y:.2f} m" if y >= 0.095 else f"{100 * y:.0f} cm", fontsize=9)
    b.set_xlabel("elevation E [°]")
    b.set_ylabel("error of 1/sin E [m]")
    b.set_ylim(0.03, 30)
    fig.tight_layout()
    save(fig, "ch09-mapping")


def gradient():
    fig, ax = plt.subplots(figsize=(7.2, 3.1))
    tilt = np.radians(5)
    x = np.array([-5.0, 5.0])
    for k, a in enumerate((0.30, 0.20, 0.12, 0.06)):
        y0, y1 = 0.6 * k, 0.6 * (k + 1)
        # layers thicken towards the left
        lo = y0 * (1 - np.tan(tilt) * x)
        hi = y1 * (1 - np.tan(tilt) * x)
        ax.fill_between(x, lo, hi, color=BLUE, alpha=a, lw=0)
        ax.plot(x, hi, color=BLUE, lw=0.8)
    ax.plot(x, [0, 0], color=INK, lw=1.6)
    el = np.radians(38)
    for side, name in ((-1, "longer path"), (1, "shorter path")):
        d = np.array([side * np.cos(el), np.sin(el)])
        # end of the path in the atmosphere
        s = 2.4 / (d[1] + 2.4 * np.tan(tilt) * d[0])
        ax.plot([0, 5.3 * d[0]], [0, 5.3 * d[1]], color=ORANGE, lw=1.2)
        ax.plot([0, s * d[0]], [0, s * d[1]], color=ORANGE, lw=3.2, solid_capstyle="round")
        ax.text(5.35 * d[0], 5.3 * d[1] + (0.42 if side < 0 else 0.12), name, color=ORANGE, ha="center", fontsize=9.5)
    ax.plot(0, 0, "o", color=INK, ms=6)
    ax.text(0, -0.42, "receiver", ha="center", fontsize=9)
    ax.text(-4.9, -0.42, "thicker atmosphere", fontsize=9)
    ax.text(4.9, -0.42, "thinner atmosphere", fontsize=9, ha="right")
    ax.set_xlim(-5.4, 5.4)
    ax.set_ylim(-0.6, 4.1)
    ax.set_aspect("equal")
    ax.axis("off")
    save(fig, "ch09-gradient")


def columns():
    s = np.linspace(np.sin(np.radians(5)), 1, 400)
    m = fraction(s, 5.8e-4, 1.46e-3, 4.39e-2)
    fig, ax = plt.subplots(figsize=(7.0, 3.8))
    ax.plot(s, m, color=ORANGE)
    ax.plot(s, np.ones_like(s), color=GREEN)
    ax.plot(s, -s, color=BLUE)
    k = s >= 0.5
    A = np.column_stack([np.ones(k.sum()), s[k]])
    c = np.linalg.lstsq(A, m[k], rcond=None)[0]
    ax.plot(s, c[0] + c[1] * s, color=GREY, ls="--", lw=1.4)
    ax.text(0.24, 4.6, "wet zenith delay, m(E)", color=ORANGE)
    ax.text(0.86, 0.45, "clock, 1", color=GREEN)
    ax.text(0.74, -0.45, "height, −sin E", color=BLUE)
    ax.text(0.10, 1.5, "best line above 30°, extended", color=GREY, fontsize=9)
    ax.set_ylim(-1.5, 8)
    ax.set_xlim(0.05, 1.0)
    ticks = [10, 20, 30, 45, 60, 90]
    ax.set_xticks(np.sin(np.radians(ticks)), [f"{v}°" for v in ticks])
    ax.set_xlabel("elevation E (axis linear in sin E)")
    ax.set_ylabel("element of the design matrix")
    save(fig, "ch09-columns")


if __name__ == "__main__":
    refractivity()
    slant_path()
    mapping()
    gradient()
    columns()
