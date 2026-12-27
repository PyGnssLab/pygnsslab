"""Figures of chapter 1: python theory/figures/ch01.py"""

import numpy as np

from style import BLUE, GREEN, GREY, INK, ORANGE, plt, save


def circle(ax, centre, radius, **kw):
    a = np.linspace(0.0, 2.0 * np.pi, 721)
    ax.plot(centre[0] + radius * np.cos(a), centre[1] + radius * np.sin(a), **kw)


def plane(ax, x, y):
    ax.set_aspect("equal")
    ax.set_xlim(*x)
    ax.set_ylim(*y)


def circles():
    fig, ax = plt.subplots(figsize=(7.0, 4.9))
    a, b, c = np.array([0.0, 0.0]), np.array([14.0, 0.0]), np.array([-9.0, 17.0])
    p, m = np.array([9.0, 12.0]), np.array([9.0, -12.0])
    circle(ax, a, 15.0, color=BLUE)
    circle(ax, b, 13.0, color=ORANGE)
    circle(ax, c, np.linalg.norm(p - c), color=GREEN, ls="--", lw=1.4)
    ax.plot([-19, 37], [0, 0], color=GREY, lw=1.0, ls=":")
    for q, name, col, dx in ((a, "A", BLUE, -1.6), (b, "B", ORANGE, 0.9), (c, "C", GREEN, -1.8)):
        ax.plot(*q, "^", color=col, ms=9)
        ax.text(q[0] + dx, q[1] + 0.8, name, color=col, fontsize=12, weight="bold")
    ax.plot([0, 9], [0, 12], color=BLUE, lw=1.0)
    ax.plot([14, 9], [0, 12], color=ORANGE, lw=1.0)
    box = dict(fc="white", ec="none", pad=1)
    ax.text(3.6, 4.8, "15 km", color=BLUE, ha="center", va="center", rotation=53, fontsize=9, bbox=box)
    ax.text(11.9, 5.0, "13 km", color=ORANGE, ha="center", va="center", rotation=-67, fontsize=9, bbox=box)
    ax.plot(*p, "o", color=INK, ms=8)
    ax.text(10.2, 14.4, "(9, 12)", ha="left", weight="bold")
    ax.plot(*m, "o", mfc="white", mec=INK, ms=8)
    ax.text(10.2, -15.6, "(9, −12)", ha="left")
    ax.text(36.5, 0.7, "mirror line", color=GREY, ha="right", fontsize=9)
    plane(ax, (-24, 37), (-17, 23))
    ax.set_xlabel("east [km]")
    ax.set_ylabel("north [km]")
    save(fig, "ch01-circles")


def clock():
    s = np.array([[-15.0, 20.0], [0.0, 20.0], [16.0, 12.0]])
    r = np.array([27.042, 20.117, 19.643])
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 4.3), sharey=True)
    for ax, q, text in ((axes[0], 0.0, "radii as measured"), (axes[1], 3.0, "all radii 3 km smaller")):
        for k, col in enumerate((BLUE, ORANGE, GREEN)):
            circle(ax, s[k], r[k] - q, color=col)
        plane(ax, (-7, 9), (-6, 10))
        ax.set_xlabel("x [km]")
        ax.text(0.0, 1.03, text, transform=ax.transAxes, weight="bold")
    axes[0].set_ylabel("y [km]")
    axes[1].plot(2, 3, "o", color=INK, ms=8)
    axes[1].text(3.4, 1.8, "receiver (2, 3)", weight="bold")
    axes[0].text(7.0, 6.2, "1", color=BLUE, weight="bold")
    axes[0].text(-6.4, 1.4, "2", color=ORANGE, weight="bold")
    axes[0].text(-4.3, 8.0, "3", color=GREEN, weight="bold")
    save(fig, "ch01-clock")


def geometry():
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.9))
    g = np.linspace(-4.2, 4.2, 281)
    x, y = np.meshgrid(g, g)
    for ax, gamma in zip(axes, (90.0, 20.0)):
        inside = np.ones(x.shape, bool)
        for k, half in enumerate((-0.5, 0.5)):
            t = np.radians(90.0 + half * gamma)
            centre = 14.0 * np.array([np.cos(t), np.sin(t)])
            d = np.hypot(x - centre[0], y - centre[1]) - 14.0
            band = np.abs(d) < 0.45
            inside &= band
            col = (BLUE, GREEN)[k]
            ax.contourf(x, y, band.astype(float), levels=[0.5, 1.5], colors=[col], alpha=0.25)
            ax.contour(x, y, d, levels=[-0.45, 0.45], colors=[col], linewidths=1.0, linestyles="solid")
            tip = 3.3 * np.array([np.cos(t), np.sin(t)])
            ax.annotate("", tip, (0, 0), arrowprops=dict(arrowstyle="->", color=col, lw=1.6))
        ax.contourf(x, y, inside.astype(float), levels=[0.5, 1.5], colors=[ORANGE], alpha=0.9)
        ax.plot(0, 0, "o", color=INK, ms=5)
        ax.text(0.0, -3.9, f"directions differ by {gamma:.0f}°", ha="center", weight="bold", bbox=dict(fc="white", ec="none", pad=2))
        plane(ax, (-4.2, 4.2), (-4.2, 4.2))
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
    axes[0].text(0.0, 3.7, "to the transmitters", ha="center", fontsize=9)
    save(fig, "ch01-geometry")


def accuracy_time():
    """README.md, Validation, "Ambiguity resolution": GPS+Galileo."""
    hours = np.array([0.5, 1.0, 2.0, 24.0])
    flt = np.array([[30.8, 13.8, 31.4], [17.8, 7.4, 19.1], [8.6, 4.3, 12.4], [1.9, 0.9, 4.3]])
    fix = np.array([[4.0, 4.0, 15.3], [3.4, 3.2, 13.0], [3.0, 2.6, 10.6], [0.6, 1.0, 5.1]])
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.5), sharey=True)
    for ax, name in zip(axes, ("horizontal", "height")):
        f, i = ((np.hypot(v[:, 0], v[:, 1]) if name == "horizontal" else v[:, 2]) for v in (flt, fix))
        ax.loglog(hours, f, "o-", color=BLUE)
        ax.loglog(hours, i, "s-", color=ORANGE)
        ax.set_xticks(hours, ["30 min", "1 h", "2 h", "24 h"])
        ax.minorticks_off()
        ax.set_yticks([1, 2, 5, 10, 20, 50], ["1", "2", "5", "10", "20", "50"])
        ax.set_ylim(0.9, 60)
        ax.set_xlabel("length of the session")
        ax.text(0.97, 0.93, name, transform=ax.transAxes, ha="right", weight="bold")
    axes[0].set_ylabel("RMS error [mm]")
    axes[0].text(1.25, 22.0, "real numbers (float)", color=BLUE)
    axes[0].text(0.62, 2.6, "integers (fixed)", color=ORANGE)
    save(fig, "ch01-accuracy-time")


circles()
clock()
geometry()
accuracy_time()
