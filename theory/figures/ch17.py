"""Figures of chapter 17 (integer ambiguities).  All curves and points are computed or simulated here."""

from math import erf, sqrt

import numpy as np
from matplotlib.patches import Ellipse, Polygon
from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save

LAM = 299792458.0 / np.array([1575.42e6, 1227.60e6])


def directions(t, lat=47.0, planes=6, per_plane=5):
    """East, north, up unit vectors to the satellites of a GPS-like constellation at time t [s]."""
    a, gm, we = 26560e3, 3.986004418e14, 7.2921151467e-5
    n, inc = np.sqrt(gm / a ** 3), np.radians(55.0)
    node = np.repeat(np.arange(planes) * 2 * np.pi / planes, per_plane)
    arg = np.tile(np.arange(per_plane) * 2 * np.pi / per_plane, planes) + node * 0.7 + n * t
    node = node - we * t
    s = a * np.stack([np.cos(node) * np.cos(arg) - np.sin(node) * np.sin(arg) * np.cos(inc),
                      np.sin(node) * np.cos(arg) + np.cos(node) * np.sin(arg) * np.cos(inc), np.sin(arg) * np.sin(inc)], axis=1)
    f = np.radians(lat)
    d = s - 6371e3 * np.array([np.cos(f), 0.0, np.sin(f)])
    d /= np.linalg.norm(d, axis=1)[:, None]
    e, nn, uu = np.array([0.0, 1.0, 0.0]), np.array([-np.sin(f), 0.0, np.cos(f)]), np.array([np.cos(f), 0.0, np.sin(f)])
    return d @ np.stack([e, nn, uu], axis=1)


def float_and_fixed():
    """Formal position sigma of a short static baseline with and without integers."""
    times = 34500 + np.arange(0, 3600 + 1, 30)
    up = np.array([directions(t)[:, 2] for t in times])
    use = np.where((up > np.sin(np.radians(10))).all(axis=0))[0]
    m, sc, sp = use.size, 0.3, 0.003
    D = np.hstack([-np.ones((m - 1, 1)), np.eye(m - 1)])
    nbb, nba, naa = np.zeros((3, 3)), np.zeros((3, 2 * m - 2)), np.zeros((2 * m - 2, 2 * m - 2))
    flt, fix = [], []
    for t in times:
        u = directions(t)[use]
        C = D @ np.diag(2.0 * (1.0 + 1.0 / u[:, 2] ** 2)) @ D.T
        W, G = np.linalg.inv(C), -D @ u
        nbb += 2 * G.T @ W @ G * (1 / sc ** 2 + 1 / sp ** 2)
        for f in (0, 1):
            k = slice(f * (m - 1), (f + 1) * (m - 1))
            nba[:, k] += G.T @ W * LAM[f] / sp ** 2
            naa[k, k] += W * LAM[f] ** 2 / sp ** 2
        q = np.linalg.inv(np.block([[nbb, nba], [nba.T, naa]]))
        flt.append(np.sqrt(np.trace(q[:3, :3])))
        fix.append(np.sqrt(np.trace(np.linalg.inv(nbb))))
    fig, ax = plt.subplots()
    minutes = (times - times[0]) / 60 + 0.5
    ax.loglog(minutes, 1e3 * np.array(flt), color=ORANGE)
    ax.loglog(minutes, 1e3 * np.array(fix), color=BLUE)
    ax.set_xlabel("observation time [min]")
    ax.set_ylabel("sigma of the position (3D) [mm]")
    ax.set_xticks([0.5, 1, 2, 5, 10, 20, 60], ["1 epoch", "1", "2", "5", "10", "20", "60"])
    ax.minorticks_off()
    ax.set_yticks([1, 10, 100, 1000], ["1", "10", "100", "1000"])
    ax.text(3, 420, "float: real-valued ambiguities", color=ORANGE)
    ax.text(3, 1.5, "fixed: integers known", color=BLUE, va="top")
    ax.set_ylim(0.5, 2500)
    save(fig, "ch17-float-fixed")
    print("satellites", m, "float", flt[0], flt[20], flt[-1], "fixed", fix[0], fix[20], fix[-1])


def voronoi_cell(Q):
    """Corners of the pull-in region of integer least squares around zero."""
    W = np.linalg.inv(Q)
    n = np.array([(i, j) for i in range(-9, 10) for j in range(-9, 10) if (i, j) != (0, 0)], float)
    half = 0.5 * np.einsum("ij,jk,ik->i", n, W, n)
    g = n @ W
    # half planes g x <= half: intersect every pair and keep the feasible points
    pts = []
    for i in range(len(n)):
        for j in range(i):
            det = g[i, 0] * g[j, 1] - g[i, 1] * g[j, 0]
            if abs(det) < 1e-12:
                continue
            p = np.array([half[i] * g[j, 1] - half[j] * g[i, 1], g[i, 0] * half[j] - g[j, 0] * half[i]]) / det
            if (g @ p <= half + 1e-9).all():
                pts.append(p)
    pts = np.array(pts)
    return pts[np.argsort(np.arctan2(pts[:, 1], pts[:, 0]))]


def ldl2(Q):
    """Q = L' diag(d) L for a 2 x 2 matrix: l21, d1, d2."""
    ell = Q[0, 1] / Q[1, 1]
    return ell, Q[0, 0] - ell * Q[0, 1], Q[1, 1]


def regions():
    Q = np.array([[0.115, 0.075], [0.075, 0.095]])
    ell, d1, d2 = ldl2(Q)
    W = np.linalg.inv(Q)
    rng = np.random.default_rng(4)
    a = rng.multivariate_normal([0, 0], Q, 200000)
    near = np.array([(i, j) for i in range(-2, 3) for j in range(-2, 3)], float)
    z2 = np.round(a[:, 1])
    ok = [np.all(np.round(a) == 0, axis=1), (z2 == 0) & (np.round(a[:, 0] - ell * (a[:, 1] - z2)) == 0)]
    dist = np.stack([np.einsum("ij,jk,ik->i", a - z, W, a - z) for z in near])
    ok.append((near[np.argmin(dist, axis=0)] == 0).all(axis=1))
    square = np.array([(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)])
    para = np.array([(-0.5 - ell * 0.5, -0.5), (0.5 - ell * 0.5, -0.5), (0.5 + ell * 0.5, 0.5), (-0.5 + ell * 0.5, 0.5)])
    fig, axes = plt.subplots(1, 3, figsize=(8.4, 3.2), sharey=True)
    for ax, name, cell, good in zip(axes, ("rounding", "bootstrapping", "integer least squares"), (square, para, voronoi_cell(Q)), ok):
        for z in near:
            ax.add_patch(Polygon(cell + z, closed=True, fill=False, ec=GREY, lw=0.8))
        ax.add_patch(Polygon(cell, closed=True, fc="#dbe8f8", ec=BLUE, lw=1.6, zorder=1))
        s = slice(0, 900)
        ax.plot(*a[s][good[s]].T, ".", ms=2.4, color=BLUE, zorder=2)
        ax.plot(*a[s][~good[s]].T, ".", ms=2.8, color=RED, zorder=2)
        ax.plot(*near.T, "+", color=INK, ms=6, mew=1.2, zorder=3)
        ax.set_xlim(-1.5, 1.5)
        ax.set_ylim(-1.5, 1.5)
        ax.set_aspect("equal")
        ax.grid(False)
        ax.set_xlabel(f"{name}\n{100 * good.mean():.1f} % correct")
        ax.set_xticks([-1, 0, 1])
        ax.set_yticks([-1, 0, 1])
    axes[0].set_ylabel("ambiguity 2 [cycles]")
    save(fig, "ch17-pull-in-regions")
    psi = lambda s: erf(1 / (2 * sqrt(2) * s))  # noqa: E731
    print("bootstrap formula", psi(sqrt(d1)) * psi(sqrt(d2)), [g.mean() for g in ok])


def ellipse(ax, centre, Q, size, **kw):
    w, v = np.linalg.eigh(Q)
    ax.add_patch(Ellipse(centre, 2 * np.sqrt(size * w[0]), 2 * np.sqrt(size * w[1]), angle=np.degrees(np.arctan2(v[1, 0], v[0, 0])), **kw))


def decorrelation():
    """The example calculated by hand in the text."""
    Q = np.array([[0.173, 0.130], [0.130, 0.100]])
    a = np.array([5.72, 3.56])
    Z = np.array([[-2.0, 1.0], [3.0, -1.0]])
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.9))
    data = (("ambiguity 1", "ambiguity 2", a, Q, np.array([5.0, 3.0]), np.round(a)),
            (r"$-2a_1+3a_2$", r"$a_1-a_2$", Z.T @ a, Z.T @ Q @ Z, Z.T @ np.array([5.0, 3.0]), Z.T @ np.round(a)))
    for ax, (xl, yl, c, q, best, wrong) in zip(axes, data):
        ellipse(ax, c, q, 25.0, fc="#dbe8f8", ec=BLUE, lw=1.6)
        g = np.round(c)
        x, y = np.meshgrid(g[0] + np.arange(-3, 4), g[1] + np.arange(-3, 4))
        ax.plot(x.ravel(), y.ravel(), ".", color=GREY, ms=6)
        ax.plot(*c, "x", color=ORANGE, ms=8, mew=2.2)
        ax.plot(*best, "o", color=GREEN, ms=8)
        ax.plot(*wrong, "s", color=RED, ms=6)
        ax.set_xlim(g[0] - 2.6, g[0] + 2.6)
        ax.set_ylim(g[1] - 2.6, g[1] + 2.6)
        ax.set_aspect("equal")
        ax.set_xlabel(xl)
        ax.set_ylabel(yl)
        ax.grid(False)
    axes[0].annotate("float solution", (5.72, 3.56), (3.5, 5.6), color=ORANGE, arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.8))
    axes[0].annotate("nearest in the metric", (5, 3), (5.3, 1.55), color=GREEN, arrowprops=dict(arrowstyle="-", color=GREEN, lw=0.8))
    axes[0].annotate("by rounding", (6, 4), (6.9, 3.15), color=RED, arrowprops=dict(arrowstyle="-", color=RED, lw=0.8))
    fig.subplots_adjust(wspace=0.32)
    save(fig, "ch17-decorrelation")


def ratio_regions():
    """Acceptance region of the ratio test and float values of a strong and a weak model."""
    base = np.array([[0.115, 0.075], [0.075, 0.095]])
    W = np.linalg.inv(base)
    near = np.array([(i, j) for i in range(-4, 5) for j in range(-4, 5)], float)

    def ratio(p):
        d = np.sort(np.stack([np.einsum("ij,jk,ik->i", p - z, W, p - z) for z in near]), axis=0)
        k = np.argmin(np.stack([np.einsum("ij,jk,ik->i", p - z, W, p - z) for z in near]), axis=0)
        return d[1] / np.maximum(d[0], 1e-12), near[k]

    g = np.linspace(-1.7, 1.7, 260)
    X, Y = np.meshgrid(g, g)
    r, _ = ratio(np.stack([X.ravel(), Y.ravel()], axis=1))
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.9), sharey=True)
    rng = np.random.default_rng(8)
    for ax, scale, name in zip(axes, (0.3, 4.0), ("strong model", "weak model")):
        ax.contourf(X, Y, r.reshape(X.shape), levels=[3, 1e12], colors=["#dbe8f8"])
        ax.contour(X, Y, r.reshape(X.shape), levels=[3], colors=[BLUE], linewidths=1.0)
        a = rng.multivariate_normal([0, 0], base * scale, 60000)
        rr, z = ratio(a)
        acc, right = rr >= 3, (z == 0).all(axis=1)
        s = slice(0, 500)
        ax.plot(*a[s][~acc[s]].T, ".", color=GREY, ms=2.5)
        ax.plot(*a[s][acc[s] & right[s]].T, ".", color=GREEN, ms=3)
        ax.plot(*a[s][acc[s] & ~right[s]].T, ".", color=RED, ms=3)
        ax.plot(*near.T, "+", color=INK, ms=6, mew=1.2)
        ax.set_xlim(-1.7, 1.7)
        ax.set_ylim(-1.7, 1.7)
        ax.set_aspect("equal")
        ax.grid(False)
        ax.set_xticks([-1, 0, 1])
        ax.set_yticks([-1, 0, 1])
        ax.set_xlabel(f"{name}: {100 * acc.mean():.0f} % accepted,\n{100 * (acc & ~right).sum() / acc.sum():.0f} % of them wrong")
        print(name, "ILS", right.mean(), "accepted", acc.mean(), "wrong among accepted", (acc & ~right).sum() / acc.sum())
    axes[0].set_ylabel("ambiguity 2 [cycles]")
    save(fig, "ch17-ratio-regions")


if __name__ == "__main__":
    float_and_fixed()
    regions()
    decorrelation()
    ratio_regions()
