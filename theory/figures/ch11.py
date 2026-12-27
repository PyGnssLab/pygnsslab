"""Figures of chapter 11 (antennas, attitude, wind-up, multipath)."""

from pathlib import Path

import numpy as np

from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save

DATA = Path(__file__).resolve().parents[2] / "tests" / "data"


def phase_centre():
    from pygnsslab import io

    fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 3.9), gridspec_kw={"width_ratios": [1.05, 1]})
    # antenna on a pillar
    a.fill([-0.55, 0.55, 0.55, -0.55], [-1.6, -1.6, -0.6, -0.6], color="#dfe5ea", lw=0)
    a.fill([-0.12, 0.12, 0.12, -0.12], [-0.6, -0.6, 0, 0], color="#c3ccd4", lw=0)
    a.fill([-1.0, 1.0, 1.0, -1.0], [0, 0, 0.32, 0.32], color="#cfd8e0", lw=0)
    th = np.linspace(0, np.pi, 60)
    a.fill(0.95 * np.cos(th), 0.32 + 1.15 * np.sin(th), color="#eef2f5", lw=1, ec=GREY)
    for y, x, color, name in ((-0.6, 0, INK, "marker"), (0, 0, RED, "antenna reference point (ARP)"), (0.72, 0.05, BLUE, "phase centre L1"),
                              (1.05, -0.04, ORANGE, "phase centre L2")):
        a.plot(x, y, "o", color=color, ms=6, zorder=5)
        a.plot([x + 0.08, 1.25], [y, y], color=color, lw=0.8)
        a.text(1.3, y, name, color=color, va="center", fontsize=9)
    a.annotate("", (-0.35, 0), (-0.35, -0.6), arrowprops=dict(arrowstyle="<->", color=INK, lw=1))
    a.text(-0.45, -0.3, "antenna height", ha="right", va="center", fontsize=9)
    a.set_xlim(-1.9, 3.6)
    a.set_ylim(-1.7, 1.7)
    a.axis("off")
    ant = io.read_antex(DATA / "igs20_sample.atx.gz").receiver("TRM29659.00     NONE")
    z = np.linspace(0, 85, 171)
    for f, color, name, pos in (("G01", BLUE, "L1", (65, -7.2)), ("G02", ORANGE, "L2", (30, -3.0))):
        b.plot(z, 1e3 * ant.pcv(f, np.radians(z)), color=color)
        b.text(*pos, name, color=color, fontsize=11, ha="center", va="bottom" if f == "G02" else "top")
    b.axhline(0, color=GREY, lw=0.8)
    b.set_xlabel("zenith angle [°]")
    b.set_ylabel("phase centre variation [mm]")
    b.set_xlim(0, 85)
    fig.tight_layout()
    save(fig, "ch11-phase-centre")


def yaw():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.8, 3.9), gridspec_kw={"width_ratios": [1, 1.15]})
    th = np.linspace(0, 2 * np.pi, 200)
    a.fill([-6.0, -1, -1, -6.0], [-1, -1, 1, 1], color="#d5dbe1", lw=0)
    a.fill(np.cos(th), np.sin(th), color=GREEN, alpha=0.5, lw=0)
    a.text(0, 0, "Earth", ha="center", va="center", fontsize=9)
    a.plot(4.1 * np.cos(th), 4.1 * np.sin(th), color=GREY, lw=1, ls="--")
    sun = np.array([1.0, 0.0])
    for m in (0, 45, 90, 135, 180, 225, 270, 315):
        mu = np.radians(m)
        r = np.array([-np.cos(mu), -np.sin(mu)])
        p = 4.1 * r
        z = -r
        x = sun - (sun @ z) * z
        if np.linalg.norm(x) < 0.1:
            # small beta: at noon and midnight x is perpendicular to the orbital plane
            a.plot(*p, "o", mfc="white", mec=ORANGE, ms=11, mew=1.6)
            a.plot(*p, ".", color=ORANGE, ms=5)
            continue
        x = x / np.linalg.norm(x)
        a.annotate("", p + 1.25 * x, p, arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=1.6))
        a.annotate("", p + 1.0 * z, p, arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.2))
        q = np.array([0.0, 1.0]) * 0.5
        a.plot(*np.stack([p - q, p + q]).T, color=BLUE, lw=3.4, solid_capstyle="butt")
    a.annotate("", (6.0, 5.2), (7.7, 5.2), arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=1.2))
    a.text(7.8, 5.75, "Sunlight", ha="right", color=ORANGE, fontsize=9)
    a.text(4.55, 0.0, "noon", fontsize=9, va="center")
    a.text(-4.55, 0.0, "midnight", fontsize=9, ha="right", va="center")
    a.annotate("", (1.2, -4.95), (-1.2, -4.95), arrowprops=dict(arrowstyle="-|>", color=GREY, lw=1.2, connectionstyle="arc3,rad=0.12"))
    a.text(0, -5.85, "motion", color=GREY, fontsize=9, ha="center")
    a.text(0.15, -2.75, "z", fontsize=10)
    a.text(1.35, -4.35, "x", color=ORANGE, fontsize=10)
    a.set_xlim(-7.6, 8)
    a.set_ylim(-6.2, 6.2)
    a.set_aspect("equal")
    a.axis("off")
    mu = np.linspace(0, 360, 2000)
    for beta, color in ((2, RED), (15, ORANGE), (50, BLUE)):
        psi = np.degrees(np.arctan2(-np.tan(np.radians(beta)), np.sin(np.radians(mu))))
        b.plot(mu, psi, color=color)
    b.text(90, -10.5, "β = 2°", color=RED, fontsize=9.5, ha="center")
    b.text(90, -29, "β = 15°", color=ORANGE, fontsize=9.5, ha="center")
    b.text(90, -65, "β = 50°", color=BLUE, fontsize=9.5, ha="center")
    b.set_xticks([0, 90, 180, 270, 360], ["0°\nmidnight", "90°", "180°\nnoon", "270°", "360°"])
    b.set_yticks([0, -45, -90, -135, -180], ["0°", "−45°", "−90°", "−135°", "−180°"])
    b.set_ylim(-185, 5)
    b.set_xlim(0, 360)
    b.set_xlabel("position in the orbit μ")
    b.set_ylabel("yaw angle ψ")
    fig.tight_layout()
    save(fig, "ch11-yaw")


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def _windup(k, xr, yr, xs, ys):
    ds = xs - k * np.sum(k * xs, axis=1, keepdims=True) - np.cross(k, ys)
    dr = xr - k * np.sum(k * xr, axis=1, keepdims=True) + np.cross(k, yr)
    w = np.arctan2(np.sum(k * np.cross(ds, dr), axis=1), np.sum(ds * dr, axis=1))
    return np.unwrap(w) / (2 * np.pi)


def windup():
    we, n = 7.2921151467e-5, 2 * np.pi / 43082.0
    inc, node, lat, lon0 = np.radians([55.0, 20.0, 47.0, 60.0])
    sun = 1.496e11 * unit(np.array([0.955, 0.296, 0.100]))
    t = np.arange(0, 43200, 60.0)
    e1 = np.array([np.cos(node), np.sin(node), 0])
    e2 = np.array([-np.cos(inc) * np.sin(node), np.cos(inc) * np.cos(node), np.sin(inc)])
    sat = 26560e3 * (np.cos(n * t)[:, None] * e1 + np.sin(n * t)[:, None] * e2)
    vel = -np.sin(n * t)[:, None] * e1 + np.cos(n * t)[:, None] * e2
    lon = lon0 + we * t
    up = np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.full(t.size, np.sin(lat))], axis=1)
    east = np.stack([-np.sin(lon), np.cos(lon), 0 * lon], axis=1)
    north = np.cross(up, east)
    los = unit(sat - 6371e3 * up)
    el = np.degrees(np.arcsin(np.sum(los * up, axis=1)))
    ez = -unit(sat)
    ey = unit(np.cross(ez, unit(sun - sat)))
    ex = np.cross(ey, ez)
    w = _windup(-los, north, -east, ex, ey)
    fixed = _windup(-los, north, -east, vel, np.cross(ez, vel))
    vis = np.flatnonzero(el > 5)
    vis = vis[: np.flatnonzero(np.diff(vis) > 1)[0] + 1] if np.any(np.diff(vis) > 1) else vis
    h = (t[vis] - t[vis[0]]) / 3600
    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    ax.plot(h, w[vis] - w[vis[0]], color=BLUE)
    ax.plot(h, fixed[vis] - fixed[vis[0]], color=GREY, ls="--", lw=1.4)
    yaw = np.degrees(np.arctan2(np.sum(ex * np.cross(ez, vel), axis=1), np.sum(ex * vel, axis=1)))
    rate = np.abs(np.gradient(np.unwrap(np.radians(yaw)), t))
    sunward = np.sum(unit(sat) * unit(sun), axis=1)[vis]
    fast = np.flatnonzero(rate[vis] > np.radians(0.02))
    for part in np.split(fast, np.flatnonzero(np.diff(fast) > 1) + 1):
        ax.axvspan(h[part[0]], h[part[-1]], color=ORANGE, alpha=0.16, lw=0)
        first = part[0] == 0
        name = "noon" if sunward[part].mean() > 0 else "midnight"
        ax.text(h[part[-1]] + 0.08 if first else h[part[0]] - 0.08, -0.22, f"{name} turn", color=ORANGE, fontsize=9.5, ha="left" if first else "right")
    ax.text(3.6, 0.245, "with yaw steering", color=BLUE, fontsize=9.5)
    ax.text(3.0, -0.02, "without turning of the satellite", color=GREY, fontsize=9.5)
    ax.set_xlabel("time since the beginning of the pass [h]")
    ax.set_ylabel("wind-up [cycles]")
    ax.set_xlim(0, h[-1])
    two = ax.secondary_yaxis("right", functions=(lambda v: v * 106.95, lambda v: v / 106.95))
    two.set_ylabel("ionosphere-free phase [mm]")
    two.spines["right"].set_visible(True)
    save(fig, "ch11-windup")
    return h, w[vis] - w[vis[0]], fixed[vis] - fixed[vis[0]], yaw[vis], el[vis]


def multipath_geometry():
    fig, ax = plt.subplots(figsize=(7.0, 4.0))
    h, el = 1.5, np.radians(35)
    d = np.array([np.cos(el), np.sin(el)])
    ant, img = np.array([0, h]), np.array([0, -h])
    ax.fill([-1.2, 6, 6, -1.2], [0, 0, -0.16, -0.16], color="#d5dbe1", lw=0)
    ax.plot([-1.2, 6], [0, 0], color=INK, lw=1.4)
    ax.plot([0, 0], [0, h], color=GREY, lw=4, solid_capstyle="butt")
    hit = np.array([h / np.tan(el), 0])
    ax.plot(*np.stack([ant, ant + 3.9 * d]).T, color=BLUE)
    ax.plot(*np.stack([hit, hit + 5.0 * d]).T, color=GREEN)
    ax.plot(*np.stack([ant, hit]).T, color=GREEN)
    ax.plot(*np.stack([img, hit]).T, color=GREEN, ls="--", lw=1.3)
    foot = img + 2 * h * np.sin(el) * d
    ax.plot(*np.stack([img, foot]).T, color=ORANGE, lw=4, alpha=0.75, solid_capstyle="butt")
    ax.plot(*np.stack([ant, foot]).T, color=INK, lw=0.9, ls=":")
    s = 0.13
    nrm = unit(ant - foot)
    c = foot + s * nrm
    ax.plot(*np.stack([c, c - s * d, foot - s * d]).T, color=INK, lw=0.8)
    for p, color, name, off, ha in ((ant, BLUE, "antenna", (-0.12, 0.05), "right"), (img, GREY, "mirror image", (-0.15, -0.05), "right")):
        ax.plot(*p, "o", color=color, ms=8)
        ax.text(p[0] + off[0], p[1] + off[1], name, color=color, ha=ha, fontsize=9.5)
    ax.annotate("", (-0.75, h), (-0.75, 0), arrowprops=dict(arrowstyle="<->", color=INK, lw=1))
    ax.text(-0.85, h / 2 - 0.05, "h", ha="right", fontsize=11)
    ax.text(0.95, -1.15, "δ = 2h sin E", color=ORANGE, fontsize=11)
    ax.text(*(ant + 2.5 * d + [-0.25, 0.25]), "direct", color=BLUE, rotation=35, fontsize=9.5, ha="center")
    ax.text(*(hit + 3.4 * d + [0.42, -0.42]), "reflected", color=GREEN, rotation=35, fontsize=9.5, ha="center")
    arc = np.radians(np.linspace(0, 35, 30))
    ax.plot(hit[0] + 0.75 * np.cos(arc), 0.75 * np.sin(arc), color=INK, lw=1)
    ax.text(hit[0] + 0.95, 0.24, "E", fontsize=11)
    ax.text(5.9, -0.42, "ground", ha="right", fontsize=9.5)
    ax.set_xlim(-1.6, 6.2)
    ax.set_ylim(-1.8, 3.9)
    ax.set_aspect("equal")
    ax.axis("off")
    save(fig, "ch11-multipath-geometry")


def multipath_error():
    lam, h = 0.19029, 1.5
    e = np.radians(np.linspace(5, 85, 4000))
    a = 0.05 + 0.35 * np.exp(-np.degrees(e) / 18)
    delta = 2 * h * np.sin(e)
    th = 2 * np.pi * delta / lam
    phase = 1e3 * lam / (2 * np.pi) * np.arctan2(a * np.sin(th), 1 + a * np.cos(th))
    code = a * np.cos(th) / (1 + a * np.cos(th)) * delta
    minutes = (e - e[0]) / 1.2e-4 / 60
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 4.0), sharex=True)
    axes[0].plot(minutes, code, color=ORANGE, lw=1.2)
    axes[0].set_ylabel("code [m]")
    axes[1].plot(minutes, phase, color=BLUE, lw=1.2)
    axes[1].set_ylabel("phase [mm]")
    axes[1].set_xlabel("time since an elevation of 5° [min]")
    bound = 1e3 * lam / (2 * np.pi) * np.arcsin(a)
    axes[1].plot(minutes, bound, color=GREY, lw=1, ls="--")
    axes[1].plot(minutes, -bound, color=GREY, lw=1, ls="--")
    axes[1].text(52, 7.6, "bound λ/2π · arcsin a", color=GREY, fontsize=9)
    axes[0].set_xlim(0, minutes[-1])
    axes[0].set_ylim(-0.42, 0.36)
    for el in (10, 20, 40, 60, 80):
        x = np.interp(np.radians(el), e, minutes)
        axes[0].text(x, 0.40, f"{el}°", fontsize=9, ha="center", color=INK)
    axes[0].text(minutes[-1], 0.40, "elevation", fontsize=9, ha="left", color=INK)
    fig.tight_layout()
    save(fig, "ch11-multipath-error")


if __name__ == "__main__":
    phase_centre()
    yaw()
    windup()
    multipath_geometry()
    multipath_error()
