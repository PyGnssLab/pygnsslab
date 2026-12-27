"""Figures of chapter 7 (orbits)."""

import sys
from pathlib import Path

import numpy as np
from matplotlib.patches import Arc, Circle

from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save

OMEGA_E, GM = 7.2921151467e-5, 3.986004418e14


def ellipse():
    e, a = 0.5, 1.0
    b = a * np.sqrt(1 - e * e)
    ecc = np.radians(48.0)
    m = ecc - e * np.sin(ecc)
    t = np.linspace(0, 2 * np.pi, 400)
    fig, ax = plt.subplots(figsize=(6.6, 5.0))
    ax.plot(a * np.cos(t), a * np.sin(t), color=GREY, lw=1.1)
    ax.plot(a * np.cos(t), b * np.sin(t), color=BLUE, lw=2.2)
    ax.plot([-a, a], [0, 0], color=GREY, lw=0.9)
    sat, up, foc = np.array([a * np.cos(ecc), b * np.sin(ecc)]), np.array([a * np.cos(ecc), a * np.sin(ecc)]), np.array([a * e, 0])
    mean = np.array([np.cos(m), np.sin(m)])
    ax.plot(*zip((0, 0), up), color=ORANGE, lw=1.5)
    ax.plot(*zip((0, 0), mean), color=GREY, lw=1.3, ls=":")
    ax.plot(*zip(foc, sat), color=BLUE, lw=1.5)
    ax.plot([up[0], up[0]], [0, up[1]], color=GREY, lw=0.9, ls="--")
    ax.add_patch(Circle(foc, 0.065, color=GREEN, zorder=5))
    ax.plot(*sat, "o", color=BLUE, ms=8, zorder=6)
    ax.plot(*up, "o", color=ORANGE, ms=5, zorder=6)
    ax.plot(*mean, "o", mfc="white", mec=GREY, ms=5, zorder=6)
    ax.plot(0, 0, "+", color=INK, ms=8)
    ax.add_patch(Arc((0, 0), 0.34, 0.34, theta1=0, theta2=48, color=ORANGE, lw=1.3))
    ax.text(0.185, 0.135, r"$\mathcal{E}$", color=ORANGE, fontsize=13, ha="left", va="center")
    ax.add_patch(Arc((0, 0), 0.66, 0.66, theta1=0, theta2=np.degrees(m), color=GREY, lw=1.1))
    ax.text(0.35, 0.075, r"$M$", color=INK, fontsize=11, ha="left", va="center", zorder=7)
    nu = np.degrees(np.arctan2(sat[1], sat[0] - foc[0]))
    ax.add_patch(Arc(foc, 0.36, 0.36, theta1=0, theta2=nu, color=BLUE, lw=1.3))
    ax.text(foc[0] + 0.18, 0.13, r"$\nu$", color=BLUE, fontsize=13)
    ax.text(0.535, 0.34, r"$r$", color=BLUE, fontsize=13)
    ax.text(0.31, 0.44, r"$a$", color=ORANGE, fontsize=13)
    ax.text(-0.55, 0.05, r"$a$", color=INK, fontsize=12, ha="center")
    ax.plot([0, 0], [0, -b], color=GREY, lw=0.9)
    ax.text(0.03, -b / 2, r"$b$", color=INK, fontsize=12)
    ax.annotate("", (0, -0.11), (a * e, -0.11), arrowprops={"arrowstyle": "<->", "color": INK, "lw": 0.8})
    ax.text(a * e / 2, -0.2, r"$ae$", ha="center", color=INK, fontsize=11)
    ax.text(foc[0], -0.17, "Earth", ha="left", color=GREEN)
    ax.text(1.04, 0, "perigee", va="center")
    ax.text(-1.04, 0, "apogee", va="center", ha="right")
    ax.annotate("satellite", sat, (0.93, 0.84), ha="left", va="center", color=BLUE, arrowprops={"arrowstyle": "-", "color": GREY, "lw": 0.8, "shrinkB": 6})
    ax.set(xlim=(-1.4, 1.42), ylim=(-1.06, 1.08), aspect="equal")
    ax.axis("off")
    save(fig, "ch07-ellipse")


def project(p, az=22.0, el=22.0):
    """Orthographic projection of points (..., 3) to the picture plane, and the depth."""
    a, h = np.radians(az), np.radians(el)
    right = np.array([-np.sin(a), np.cos(a), 0])
    view = np.array([np.cos(h) * np.cos(a), np.cos(h) * np.sin(a), np.sin(h)])
    up = np.cross(view, right)
    p = np.asarray(p, dtype=float)
    return np.stack([p @ right, p @ up], -1), p @ view


def elements():
    node, inc, peri, nu = np.radians([62.0, 50.0, 48.0, 40.0])
    fig, ax = plt.subplots(figsize=(6.8, 5.0))
    t = np.linspace(0, 2 * np.pi, 721)
    r3 = lambda w: np.array([[np.cos(w), -np.sin(w), 0], [np.sin(w), np.cos(w), 0], [0, 0, 1]])
    r1 = lambda w: np.array([[1, 0, 0], [0, np.cos(w), -np.sin(w)], [0, np.sin(w), np.cos(w)]])
    turn = r3(node) @ r1(inc)
    circle = np.stack([np.cos(t), np.sin(t), 0 * t], -1)
    orbit = circle @ turn.T
    line = lambda p, **kw: ax.plot(*project(p)[0].T, **kw)
    # equatorial plane and orbit
    ax.fill(*project(circle)[0].T, color="#eef1f4", zorder=0)
    line(circle, color=GREY, lw=1.2)
    ax.fill(*project(orbit)[0].T, color=BLUE, alpha=0.07, zorder=1)
    below = orbit[:, 2] < 0
    for part, style in ((~below, "-"), (below, "--")):
        q = np.where(part[:, None], orbit, np.nan)
        line(q, color=BLUE, lw=2.0, ls=style)
    # axes
    for v, name in (((1.28, 0, 0), r"$x$"), ((0, 0, 1.12), r"$z$")):
        a = project(np.array([(0, 0, 0), v]))[0]
        ax.annotate("", a[1], a[0], arrowprops={"arrowstyle": "->", "color": INK, "lw": 1.0, "shrinkA": 0, "shrinkB": 0})
        ax.text(*(a[1] * 1.05), name, ha="center", va="center", fontsize=12)
    n = np.array([np.cos(node), np.sin(node), 0])
    line(np.array([-n, n]), color=GREY, lw=1.0, ls=":")
    pvec, svec = turn @ np.array([np.cos(peri), np.sin(peri), 0]), turn @ np.array([np.cos(peri + nu), np.sin(peri + nu), 0])
    line(np.array([0 * n, pvec]), color=GREEN, lw=1.2)
    line(np.array([0 * n, svec]), color=BLUE, lw=1.2)
    # arcs of the angles
    def arc(points, colour, text, offset):
        line(points, color=colour, lw=2.0)
        mid = project(points[len(points) // 2])[0]
        ax.text(mid[0] + offset[0], mid[1] + offset[1], text, color=colour, fontsize=14, ha="center", va="center")
    s = np.linspace(0, 1, 60)
    arc(np.stack([0.5 * np.cos(s * node), 0.5 * np.sin(s * node), 0 * s], -1), ORANGE, r"$\Omega$", (0.02, -0.075))
    ang = s * peri
    arc((0.42 * np.stack([np.cos(ang), np.sin(ang), 0 * s], -1)) @ turn.T, GREEN, r"$\omega_p$", (0.11, 0.05))
    ang = peri + s * nu
    arc((0.52 * np.stack([np.cos(ang), np.sin(ang), 0 * s], -1)) @ turn.T, BLUE, r"$\nu$", (0.02, 0.09))
    # inclination at the node: between the equator and the orbit, both in the forward direction
    east = np.array([-np.sin(node), np.cos(node), 0])
    ang = s * inc
    arc(n + 0.27 * (np.cos(ang)[:, None] * east + np.sin(ang)[:, None] * np.array([0, 0, 1.0])), RED, r"$i$", (0.05, 0.03))
    for v in (east, np.cos(inc) * east + np.sin(inc) * np.array([0, 0, 1.0])):
        line(np.array([n, n + 0.36 * v]), color=RED, lw=0.9)
    pt = lambda v: project(v)[0]
    ax.plot(*pt(n), "o", color=INK, ms=5)
    ax.annotate("ascending node", pt(n), pt(n) + np.array([0.22, -0.26]), ha="left", va="center", arrowprops={"arrowstyle": "-", "color": GREY, "lw": 0.8})
    ax.plot(*pt(pvec), "o", color=GREEN, ms=6)
    ax.text(*(pt(pvec) + np.array([0.05, 0.04])), "perigee", color=GREEN)
    ax.plot(*pt(svec), "o", color=BLUE, ms=8)
    ax.text(*(pt(svec) + np.array([0.02, 0.08])), "satellite", color=BLUE, ha="center")
    ax.text(*(pt(np.array([np.cos(4.2), np.sin(4.2), 0])) + np.array([-0.04, 0.0])), "equator", color=INK, ha="right", fontsize=9.5)
    ax.text(*(pt(np.array([1.28, 0, 0])) + np.array([0.06, -0.06])), "to the vernal equinox", color=INK, ha="left", va="top", fontsize=9.5)
    ax.set(xlim=(-1.25, 1.6), ylim=(-1.05, 1.18), aspect="equal")
    ax.axis("off")
    save(fig, "ch07-elements")


def sagnac():
    fig, ax = plt.subplots(figsize=(6.4, 4.3))
    R, a, w = 1.0, 3.6, np.radians(16)
    t = np.linspace(0, 2 * np.pi, 200)
    ax.fill(R * np.cos(t), R * np.sin(t), color="#e6f0ea")
    ax.plot(R * np.cos(t), R * np.sin(t), color=GREEN, lw=1.5)
    s0 = np.radians(8)
    arc = np.linspace(-0.25, 0.75, 100)
    ax.plot(a * np.cos(arc), a * np.sin(arc), color=GREY, lw=0.9, ls="--")
    S = a * np.array([np.cos(s0 + w), np.sin(s0 + w)])
    S2 = a * np.array([np.cos(s0), np.sin(s0)])
    r0, r1 = np.radians(38), np.radians(38) + w
    A, B = R * np.array([np.cos(r0), np.sin(r0)]), R * np.array([np.cos(r1), np.sin(r1)])
    ax.plot(*zip(S, B), color=BLUE)
    ax.plot(*zip(S2, A), color=ORANGE, ls="--")
    for p, c, name, off, ha in ((S, BLUE, "S at emission", (0.2, 0.12), "left"), (B, BLUE, "receiver at reception", (0.1, 0.42), "center"), (S2, ORANGE, "S turned back", (0.2, -0.1), "left"),
                                (A, GREY, "receiver at emission", (0.0, 0.0), "left")):
        ax.plot(*p, "o", color=c, ms=7)
        if name != "receiver at emission":
            ax.text(p[0] + off[0], p[1] + off[1], name, color=c, ha=ha, va="center", fontsize=9.5)
    ax.text(1.13, 0.33, "receiver at emission", fontsize=9.5, color=INK, ha="left", va="center")
    for p in (A, B):
        ax.plot(*zip((0, 0), p), color=GREY, lw=0.8, ls=":")
    for rad, start in ((0.78, r0), (a + 0.16, s0)):
        q = np.linspace(start + 0.02, start + w - 0.02, 30)
        ax.annotate("", (rad * np.cos(q[-1]), rad * np.sin(q[-1])), (rad * np.cos(q[0]), rad * np.sin(q[0])),
                    arrowprops={"arrowstyle": "->" if rad < 2 else "<-", "color": INK, "lw": 1.0, "connectionstyle": "arc3,rad=0.12",
                                "shrinkA": 0, "shrinkB": 0, "mutation_scale": 9})
    ax.text(0.17, 0.62, r"$\omega_e\tau$", ha="center", va="center", fontsize=11)
    ax.text(a + 0.3, a * np.sin(s0 + w / 2), r"$\omega_e\tau$", ha="left", va="center", fontsize=11)
    ax.set(xlim=(-1.1, 5.0), ylim=(-1.1, 2.0), aspect="equal")
    ax.axis("off")
    save(fig, "ch07-sagnac")


def lagrange(nodes, values, x):
    out = 0.0
    for j in range(len(nodes)):
        others = np.delete(nodes, j)
        out = out + values[j] * np.prod((x - others) / (nodes[j] - others))
    return out


def interpolation():
    sys.path.insert(0, str(Path(__file__).parents[2] / "src"))
    from pygnsslab import io

    sp3 = io.read_sp3(Path(__file__).parents[2] / "tests/data/COD0OPSFIN_20241000000_ORB_sample.SP3.gz")
    t = (sp3.epochs - sp3.epochs[0]) / np.timedelta64(1, "s")

    def turn(p, w):
        c, s = np.cos(w), np.sin(w)
        return np.stack([c * p[..., 0] + s * p[..., 1], -s * p[..., 0] + c * p[..., 1], p[..., 2]], -1)

    def real(n):
        nodes, out = np.arange(0, 3 * n, 3), []
        for k in range(1, nodes[-1]):
            if k % 3:
                q = np.array([turn(sp3.pos[j], OMEGA_E * (t[k] - t[j])) for j in nodes])
                d = lagrange(t[nodes], q, t[k]) - sp3.pos[k]
                out.append((t[k] / 3600, 1000 * np.sqrt(np.mean(np.sum(d**2, 1)))))
        return np.array(out)

    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    for n, colour in ((7, ORANGE), (11, BLUE)):
        q = real(n)
        ax.semilogy(q[:, 0], q[:, 1], "o-", color=colour, ms=4, lw=1.3)
    # exact Kepler orbit, e = 0.01, in the frame turned to the wanted time
    a, e = 26560e3, 0.01
    n0 = np.sqrt(GM / a**3)

    def kepler(x, t0):
        m = n0 * (x + t0)
        ecc = m
        for _ in range(12):
            ecc = m + e * np.sin(ecc)
        return np.stack([a * (np.cos(ecc) - e), a * np.sqrt(1 - e * e) * np.sin(ecc)], -1)

    nodes = np.arange(11) * 900.0
    x = np.array([k * 300.0 for k in range(1, 30) if k % 3])
    err = np.zeros((40, x.size))
    for i, t0 in enumerate(np.linspace(0, 43000, 40)):
        for j, xj in enumerate(x):
            err[i, j] = np.linalg.norm(lagrange(nodes, kepler(nodes, t0), xj) - kepler(xj, t0))
    ax.semilogy(x / 3600, 1000 * np.sqrt(np.mean(err**2, 0)), "--", color=BLUE, lw=1.3)
    ax.text(0.55, 290, "7 nodes", color=ORANGE, ha="left", va="center")
    ax.text(1.75, 5.2, "11 nodes", color=BLUE, ha="left", va="center")
    ax.text(1.25, 0.0022, "11 nodes, exact orbit (simulated)", color=BLUE, ha="center", va="center")
    ax.set(xlabel="time from the first node [h]", ylabel="position error [mm]", xlim=(0, 2.5), ylim=(3e-4, 1e3))
    save(fig, "ch07-interpolation")


def ground_tracks():
    def track(a, e, i, peri, node, m0, hours):
        t = np.linspace(0, hours * 3600, 3000)
        m = np.sqrt(GM / a**3) * t + m0
        ecc = m.copy()
        for _ in range(15):
            ecc = m + e * np.sin(ecc)
        u = np.arctan2(np.sqrt(1 - e * e) * np.sin(ecc), np.cos(ecc) - e) + peri
        lat = np.arcsin(np.sin(u) * np.sin(i))
        lon = np.arctan2(np.sin(u) * np.cos(i), np.cos(u)) + node - OMEGA_E * t
        lon = (np.degrees(lon) + 180) % 360 - 180
        lat = np.degrees(lat)
        jump = np.abs(np.diff(lon, append=lon[-1])) > 180
        lon[jump] = np.nan
        return lon, lat

    sid = 86164.0905 / 3600
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    rad = np.radians
    ax.plot(*track(29600e3, 0.0, rad(56), 0.0, rad(20), 0.0, sid), color=GREEN, lw=1.1, alpha=0.8)
    ax.plot(*track(26560e3, 0.0, rad(55), 0.0, rad(-60), 0.0, sid), color=BLUE, lw=2.0)
    ax.plot(*track(42164e3, 0.0, rad(55), 0.0, rad(110), 0.0, sid), color=ORANGE, lw=2.2)
    ax.plot(0, 0, "o", color=RED, ms=8)
    box = {"facecolor": "white", "edgecolor": "none", "pad": 1.0}
    ax.text(-0, -9.5, "GEO", color=RED, ha="center", bbox=box)
    ax.text(110, 64, "IGSO", color=ORANGE, ha="center", bbox=box)
    ax.text(-150, 64, "GPS", color=BLUE, ha="center", bbox=box)
    ax.text(-15, 64, "Galileo", color=GREEN, ha="center", bbox=box)
    ax.axhline(0, color=GREY, lw=0.9)
    ax.set(xlabel="longitude [deg]", ylabel="latitude [deg]", xlim=(-180, 180), ylim=(-75, 75), xticks=range(-180, 181, 60), yticks=range(-60, 61, 30))
    save(fig, "ch07-ground-tracks")


if __name__ == "__main__":
    ellipse()
    elements()
    sagnac()
    interpolation()
    ground_tracks()
