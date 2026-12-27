"""Figures of chapter 3: python theory/figures/ch03.py"""

import numpy as np
from matplotlib.patches import Arc, Circle, Ellipse

from pygnsslab import coords, frames
from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save


def arrow(ax, start, end, color, lw=1.8, zorder=4):
    ax.annotate("", end, start, arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, shrinkA=0, shrinkB=0), zorder=zorder)


def bare(ax):
    ax.grid(False)
    ax.axis("off")
    ax.set_aspect("equal")


def ellipsoid():
    f = 0.34
    a, e2 = 1.0, f * (2.0 - f)
    lat, h = np.radians(48.0), 0.36
    rn = a / np.sqrt(1.0 - e2 * np.sin(lat) ** 2)
    q = np.array([rn * np.cos(lat), rn * (1.0 - e2) * np.sin(lat)])
    n = np.array([np.cos(lat), np.sin(lat)])
    p, c = q + h * n, q - rn * n
    k = q - q[1] / np.sin(lat) * n                       # intersection with the equatorial plane
    fig, ax = plt.subplots(figsize=(7.0, 4.9))
    bare(ax)
    t = np.linspace(0.0, 2.0 * np.pi, 400)
    ax.fill(np.cos(t), (1 - f) * np.sin(t), color="#eef4fb", zorder=0)
    ax.plot(np.cos(t), (1 - f) * np.sin(t), color=BLUE)
    ax.plot([-1.12, 1.35], [0, 0], color=GREY, lw=1.0)
    ax.plot([0, 0], [-0.85, 1.02], color=GREY, lw=1.0)
    ax.text(1.37, 0.0, "equator", va="center", color=GREY, fontsize=9)
    ax.text(0.0, 1.05, "axis of rotation", ha="center", color=GREY, fontsize=9)
    ax.plot([c[0], q[0]], [c[1], q[1]], color=ORANGE)
    ax.plot([q[0], p[0]], [q[1], p[1]], color=ORANGE, ls="--")
    ax.plot([0, p[0]], [0, p[1]], color=GREEN, lw=1.4)
    ax.add_patch(Arc(k, 0.42, 0.42, theta1=0, theta2=48, color=ORANGE, lw=1.4))
    ax.text(k[0] + 0.245, 0.07, r"$\varphi$", color=ORANGE, fontsize=14)
    psi = np.degrees(np.arctan2(p[1], p[0]))
    ax.add_patch(Arc((0, 0), 0.30, 0.30, theta1=0, theta2=psi, color=GREEN, lw=1.4))
    ax.text(0.17, 0.035, r"$\psi$", color=GREEN, fontsize=13)
    for z, name, dx, dy in ((p, "P", 0.04, 0.0), (q, "Q", 0.05, -0.05), (c, "C", -0.09, -0.02), ((0, 0), "O", -0.09, -0.09)):
        ax.plot(*z, "o", color=INK, ms=5, zorder=5)
        ax.text(z[0] + dx, z[1] + dy, name, weight="bold")
    ax.text(*(0.5 * (p + q) + [0.05, -0.05]), "$h$", color=ORANGE, fontsize=13)
    ax.text(*(c + 0.21 * rn * n + [0.05, -0.05]), "$R_N$", color=ORANGE, fontsize=13)
    ax.text(0.92, -0.44, r"$\varphi$: geodetic latitude, with the normal", color=ORANGE, fontsize=9)
    ax.text(0.92, -0.56, r"$\psi$: geocentric latitude, with the centre", color=GREEN, fontsize=9)
    ax.set_xlim(-1.2, 1.95)
    ax.set_ylim(-0.95, 1.15)
    save(fig, "ch03-ellipsoid")


def enu():
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.3), gridspec_kw=dict(width_ratios=[1.0, 1.05]))
    # ---- globe in orthographic projection ---------------------------------
    ax = axes[0]
    bare(ax)
    lat0, lon0 = np.radians(22.0), np.radians(58.0)
    view = coords.enu_rotation(lat0, lon0)

    def pr(x):
        return (view @ np.asarray(x, dtype=float).T).T[..., :2]

    def curve(x, **kw):
        y = (view @ np.asarray(x).T).T
        front = y[:, 2] >= 0
        s = np.where(front[:, None], y[:, :2], np.nan)
        ax.plot(s[:, 0], s[:, 1], **kw)

    ax.add_patch(Circle((0, 0), 1.0, fc="#eef4fb", ec=BLUE, lw=1.4))
    t = np.linspace(0.0, 2.0 * np.pi, 361)

    def sph(lat, lon):
        return np.stack(np.broadcast_arrays(np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)), axis=-1)

    curve(sph(0.0 * t, t), color=GREY, lw=1.0)
    half = np.linspace(-np.pi / 2, np.pi / 2, 181)
    curve(sph(half, 0.0), color=GREY, lw=1.0)
    la, lo = np.radians(30.0), np.radians(28.0)
    curve(sph(half, lo), color=GREY, lw=0.8, ls=":")
    curve(sph(la, t), color=GREY, lw=0.8, ls=":")
    for v, name, off in (((1.75, 0, 0), "X", (-0.10, -0.14)), ((0, 1.55, 0), "Y", (0.08, -0.03)), ((0, 0, 1.5), "Z", (-0.04, 0.06))):
        inner, outer = pr(np.asarray(v) / np.linalg.norm(v)), pr(v)
        ax.plot([0, inner[0]], [0, inner[1]], color=INK, lw=1.0, ls=":")
        arrow(ax, inner, outer, INK, lw=1.4)
        ax.text(outer[0] + off[0], outer[1] + off[1], name, weight="bold")
    r = coords.enu_rotation(la, lo)
    p = sph(la, lo)
    ax.plot(*pr(p), "o", color=INK, ms=5, zorder=6)
    for k, (name, col, off) in enumerate((("east", GREEN, (0.04, -0.06)), ("north", BLUE, (0.05, 0.03)), ("up", ORANGE, (-0.22, -0.02)))):
        end = pr(p + 0.62 * r[k])
        arrow(ax, pr(p), end, col, lw=2.0, zorder=5)
        ax.text(end[0] + off[0], end[1] + off[1], name, color=col, weight="bold", bbox=dict(fc="#eef4fb", ec="none", pad=0.6), zorder=5)
    ax.set_xlim(-1.75, 1.6)
    ax.set_ylim(-1.35, 1.65)
    # ---- local horizon -----------------------------------------------------
    ax = axes[1]
    bare(ax)
    vl, vo = np.radians(24.0), np.radians(-104.0)               # view of the local system
    ex = np.array([-np.sin(vo), np.cos(vo), 0.0])
    ey = np.array([-np.sin(vl) * np.cos(vo), -np.sin(vl) * np.sin(vo), np.cos(vl)])

    def q(e, n, u=0.0):
        x = np.array([e, n, u])
        return np.array([ex @ x, ey @ x])

    ring = np.array([q(np.sin(s), np.cos(s)) for s in t])
    ax.fill(ring[:, 0], ring[:, 1], color="#f3f5f7", zorder=0)
    ax.plot(ring[:, 0], ring[:, 1], color=GREY, lw=1.0)
    az, el = np.radians(76.0), np.radians(50.0)
    sat = 1.25 * np.array([np.sin(az) * np.cos(el), np.cos(az) * np.cos(el), np.sin(el)])
    foot = q(sat[0], sat[1])
    o = q(0, 0)
    for v, name, col, off in (((1.15, 0, 0), "east", GREEN, (0.03, -0.10)), ((0, 1.15, 0), "north", BLUE, (-0.20, 0.06)), ((0, 0, 1.15), "up", ORANGE, (-0.05, 0.05))):
        arrow(ax, o, q(*v), col, lw=2.0)
        ax.text(*(q(*v) + off), name, color=col, weight="bold")
    s2 = q(*sat)
    arrow(ax, o, s2, INK, lw=1.8)
    ax.plot(*s2, "s", color=INK, ms=8)
    ax.text(s2[0] + 0.07, s2[1], "satellite", va="center", weight="bold")
    ax.plot([s2[0], foot[0]], [s2[1], foot[1]], color=GREY, lw=1.0, ls=":")
    ax.plot([o[0], foot[0]], [o[1], foot[1]], color=GREY, lw=1.0, ls="--")
    arc = np.array([q(0.38 * np.sin(s), 0.38 * np.cos(s)) for s in np.linspace(0, az, 60)])
    ax.plot(arc[:, 0], arc[:, 1], color=RED, lw=1.8)
    mid = q(0.51 * np.sin(0.6 * az), 0.51 * np.cos(0.6 * az))
    ax.text(*mid, r"$\alpha$", color=RED, fontsize=14, ha="center", va="center")
    arc = np.array([q(0.82 * np.sin(az) * np.cos(s), 0.82 * np.cos(az) * np.cos(s), 0.82 * np.sin(s)) for s in np.linspace(0, el, 60)])
    ax.plot(arc[:, 0], arc[:, 1], color=RED, lw=1.8)
    mid = q(0.95 * np.sin(az) * np.cos(0.35 * el), 0.95 * np.cos(az) * np.cos(0.35 * el), 0.95 * np.sin(0.35 * el))
    ax.text(*mid, "$E$", color=RED, fontsize=14, ha="center", va="center")
    ax.plot(*o, "o", color=INK, ms=5, zorder=6)
    ax.set_xlim(-1.15, 1.75)
    ax.set_ylim(-0.62, 1.45)
    save(fig, "ch03-enu")


def ellipse():
    lat, lon = np.radians(49.144201141), np.radians(12.878915128)
    r = coords.enu_rotation(lat, lon)
    q = (r @ np.array([[39.0, 1.0, 30.0], [1.0, 8.0, 7.0], [30.0, 7.0, 59.0]]) @ r.T)[:2, :2]
    pts = np.random.default_rng(5).multivariate_normal([0, 0], q, 700)
    w, v = np.linalg.eigh(q)
    az = np.degrees(np.arctan2(v[0, 1], v[1, 1])) % 180.0
    fig, ax = plt.subplots(figsize=(5.4, 5.0))
    ax.plot(pts[:, 0], pts[:, 1], ".", color=GREY, ms=3.5, alpha=0.7)
    for k, col in ((1.0, BLUE), (2.4477, ORANGE)):
        ax.add_patch(Ellipse((0, 0), 2 * k * np.sqrt(w[1]), 2 * k * np.sqrt(w[0]), angle=90.0 - az, fc="none", ec=col, lw=2.2, zorder=4))
    box = dict(fc="white", ec="none", pad=1.5, alpha=0.9)
    ax.annotate("standard ellipse\n(39 %)", (-2.6, 0.9), (-13.4, 6.4), color=BLUE, bbox=box, arrowprops=dict(arrowstyle="-", color=BLUE))
    ax.annotate("95 % ellipse", (5.7, -2.9), (7.4, -8.2), color=ORANGE, bbox=box, arrowprops=dict(arrowstyle="-", color=ORANGE))
    ax.set_aspect("equal")
    ax.set_xlim(-14, 14)
    ax.set_ylim(-14, 14)
    ax.set_xlabel("east [mm]")
    ax.set_ylabel("north [mm]")
    save(fig, "ch03-ellipse")


def conventions():
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 4.0))
    ang = np.radians(24.0)
    p = np.array([0.78, 0.66])
    c, s = np.cos(ang), np.sin(ang)
    for ax in axes:
        bare(ax)
        ax.set_xlim(-0.55, 1.45)
        ax.set_ylim(-0.32, 1.38)
    ax = axes[0]
    for end, name, off in (((1.3, 0), "x", (0.03, -0.03)), ((0, 1.2), "y", (-0.03, 0.04))):
        arrow(ax, (0, 0), end, INK, lw=1.4)
        ax.text(end[0] + off[0], end[1] + off[1], name)
    p2 = np.array([c * p[0] - s * p[1], s * p[0] + c * p[1]])
    ax.plot(*p, "o", mfc="white", mec=ORANGE, ms=9, mew=1.8)
    ax.plot(*p2, "o", color=ORANGE, ms=9)
    r, a0 = np.hypot(*p), np.degrees(np.arctan2(p[1], p[0]))
    t = np.radians(np.linspace(a0 + 4, a0 + np.degrees(ang) - 5, 40))
    ax.plot(r * np.cos(t), r * np.sin(t), color=RED, lw=1.8)
    arrow(ax, (r * np.cos(t[-2]), r * np.sin(t[-2])), (r * np.cos(t[-1] + 0.03), r * np.sin(t[-1] + 0.03)), RED)
    ax.plot([0, p2[0]], [p2[1], p2[1]], color=ORANGE, lw=1.0, ls=":")
    ax.plot([0, p[0]], [p[1], p[1]], color=ORANGE, lw=1.0, ls=":")
    ax.text(-0.04, p[1], "$y$", ha="right", va="center", color=ORANGE, fontsize=13)
    ax.text(-0.04, p2[1], "$y'$ (larger)", ha="right", va="center", color=ORANGE)
    ax.text(0.45, -0.25, "the point is rotated:\nposition vector convention", ha="center", va="center", weight="bold", fontsize=9)
    ax = axes[1]
    for end, name, off in (((1.3, 0), "x", (0.03, -0.03)), ((0, 1.2), "y", (0.03, 0.03))):
        ax.plot([0, end[0]], [0, end[1]], color=GREY, lw=1.0, ls="--")
        ax.text(end[0] + off[0], end[1] + off[1], name, color=GREY)
    for end, name, off in (((1.3 * c, 1.3 * s), "x'", (0.03, 0.0)), ((-1.2 * s, 1.2 * c), "y'", (-0.05, 0.04))):
        arrow(ax, (0, 0), end, BLUE, lw=1.6)
        ax.text(end[0] + off[0], end[1] + off[1], name, color=BLUE)
    ax.add_patch(Arc((0, 0), 0.9, 0.9, theta1=0, theta2=24, color=RED, lw=1.8))
    ax.plot(*p, "o", color=ORANGE, ms=9)
    y2 = -s * p[0] + c * p[1]
    foot = p - y2 * np.array([-s, c])
    ax.plot([p[0], foot[0]], [p[1], foot[1]], color=ORANGE, lw=2.0)
    ax.text(*(0.5 * (p + foot) + [-0.07, 0.0]), "$y'$ (smaller)", color=ORANGE, va="center", ha="right")
    ax.text(0.45, -0.25, "the axes are rotated:\ncoordinate frame convention", ha="center", va="center", weight="bold", fontsize=9)
    save(fig, "ch03-conventions")


def mercator():
    from pygnsslab.projection import TransverseMercator

    p = TransverseMercator(0.0, 1.0, 0.0, 0.0)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.4, 4.3), gridspec_kw=dict(width_ratios=(1.0, 1.35)))
    bare(ax)
    line = np.linspace(-30, 30, 121)
    for lat in range(0, 81, 10):
        e, n = p.forward(np.full(line.size, float(lat)), line)
        ax.plot(e / 1e6, n / 1e6, color=GREY, lw=0.8)
        ax.text(e[-1] / 1e6 + 0.12, n[-1] / 1e6, f"{lat}\u00b0", color=GREY, fontsize=8, va="center")
    line = np.linspace(0, 80, 121)
    for lon in range(-30, 31, 10):
        e, n = p.forward(line, np.full(line.size, float(lon)))
        ax.plot(e / 1e6, n / 1e6, color=ORANGE if lon == 0 else BLUE, lw=1.8 if lon == 0 else 0.9)
        ax.text(e[0] / 1e6, -0.18, f"{lon}\u00b0".replace("-", "\u2212"), color=ORANGE if lon == 0 else BLUE, fontsize=8, ha="center", va="top")
    ax.set(xlim=(-3.7, 4.0), ylim=(-0.75, 9.6))
    y = np.linspace(-300, 300, 301)
    for k0, color, text, at in ((0.9996, BLUE, "UTM, scale 0.9996", (-60, -520)), (1.0, ORANGE, "scale 1", (0, 90))):
        q = TransverseMercator(0.0, k0, 0.0, 0.0)
        lat, lon = q.inverse(1e3 * y, np.full(y.size, 4.5e6))
        bx.plot(y, 1e6 * (q.factors(lat, lon)[1] - 1), color=color, lw=1.8)
        bx.text(*at, text, color=color, ha="center")
    bx.axhline(0, color=INK, lw=0.7)
    bx.set(xlabel="distance from the central meridian [km]", ylabel="map longer than ellipsoid [mm per km]", xlim=(-300, 300), ylim=(-620, 1150))
    fig.tight_layout()
    save(fig, "ch03-mercator")


def drift():
    x0 = np.array([4075580.2420, 931854.1279, 4801568.3264])
    lat, lon, _ = (float(v) for v in coords.ecef_to_geodetic(x0))
    t = np.linspace(1989.0, 2030.0, 83)
    itrf = np.array([frames.transform(x0, "ITRF2020", "ITRF2020", 1989.0, plate="EURA", target_epoch=float(u))[0] for u in t])
    etrf = np.array([frames.transform(x, "ITRF2020", "ETRF2020", float(u))[0] for x, u in zip(itrf, t)])
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.5), sharey=True)
    for k, (ax, name) in enumerate(zip(axes, ("east", "north"))):
        for x, col in ((itrf, BLUE), (etrf, ORANGE)):
            ax.plot(t, 100 * coords.ecef_to_enu(x - itrf[0], lat, lon)[:, k], color=col, lw=2.2)
        ax.set_xlabel("year")
        ax.text(0.04, 0.92, name, transform=ax.transAxes, weight="bold")
    axes[0].set_ylabel("shift since 1989.0 [cm]")
    axes[0].text(2010.5, 53.0, "ITRF2020", color=BLUE, ha="right")
    axes[0].text(2010.0, 4.0, "ETRF2020", color=ORANGE, ha="center")
    save(fig, "ch03-drift")


ellipsoid()
enu()
ellipse()
conventions()
mercator()
drift()
