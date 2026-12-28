"""Figures of chapter 15."""

import numpy as np
from style import BLUE, GREEN, GREY, ORANGE, RED, plt, save


def satellites(t, planes=6, per_plane=4, a=26.56e6, inc=np.radians(55.0)):
    i, j = np.divmod(np.arange(planes * per_plane), per_plane)
    node = 2 * np.pi * i / planes - 7.2921151467e-5 * t
    v = 2 * np.pi * (j / per_plane + i / (planes * per_plane)) + np.sqrt(3.986004418e14 / a**3) * t
    return a * np.column_stack([np.cos(node) * np.cos(v) - np.sin(node) * np.sin(v) * np.cos(inc),
                                np.sin(node) * np.cos(v) + np.cos(node) * np.sin(v) * np.cos(inc), np.sin(v) * np.sin(inc)])


def station(lat, lon, radius=6371e3):
    sl, cl, so, co = np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    return radius * np.array([cl * co, cl * so, sl]), np.array([[-so, co, 0], [-sl * co, -sl * so, cl], [cl * co, cl * so, sl]])


def directions(t, place):
    d = (satellites(t) - place[0]) @ place[1].T
    return d / np.linalg.norm(d, axis=1)[:, None]


def converge(start, epochs, place, step=30.0, phase=True, known_ambiguities=False):
    Q = np.diag([100.0**2] * 4 + [0.3**2] + [1e-12 if known_ambiguities else 60.0**2] * 24)
    out = []
    for k in range(epochs):
        u = directions(start + k * step, place)
        s = np.where(u[:, 2] > np.sin(np.radians(7.0)))[0]
        m, se = len(s), u[s, 2]
        Q[4, 4] += 1e-4**2 * step
        Q[3, :] = Q[:, 3] = 0.0
        Q[3, 3] = 100.0**2
        A = np.zeros((2 * m, 29))
        A[:, :5] = np.tile(np.column_stack([-u[s], np.ones(m), 1 / se]), (2, 1))
        A[m + np.arange(m), 5 + s] = 1.0
        scale = 2.98 * np.sqrt(1 + 1 / se**2)
        R = np.concatenate([(0.3 * scale)**2, (0.003 * scale if phase else 1e6 * scale)**2])
        K = np.linalg.solve(A @ Q @ A.T + np.diag(R), A @ Q).T
        Q = Q - K @ A @ Q
        Q = 0.5 * (Q + Q.T)
        out.append(np.sqrt(np.diag(Q)[:3]))
    return np.array(out)


PLACE = station(np.radians(47.0), np.radians(8.0))


def convergence():
    starts = np.arange(0, 86164, 7200)
    n = 361
    mean = lambda **o: 100 * np.sqrt(np.mean([converge(s, n, PLACE, **o)**2 for s in starts], axis=0))  # noqa: E731
    both, code, known = mean(), mean(phase=False), mean(known_ambiguities=True)
    t = np.arange(n) * 0.5
    fig, axes = plt.subplots(1, 3, figsize=(9.2, 3.7), sharey=True)
    for i, (ax, name) in enumerate(zip(axes, ("east", "north", "up"))):
        ax.loglog(t[1:], code[1:, i], color=GREY)
        ax.loglog(t[1:], both[1:, i], color=BLUE)
        ax.loglog(t[1:], known[1:, i], color=GREEN)
        ax.loglog(t[20:], both[60, i] * 1.6 * (t[20:] / 30.0) ** -1.5, color=ORANGE, ls=":", lw=1.4)
        ax.set_xticks([1, 10, 60, 180])
        ax.set_xticklabels(["1", "10", "60", "180"])
        ax.set_xlim(0.5, 200)
        ax.set_ylim(0.05, 600)
        ax.set_yticks([0.1, 1, 10, 100])
        ax.set_yticklabels(["0.1", "1", "10", "100"])
        ax.minorticks_off()
        ax.set_xlabel("time [min]")
        ax.text(0.97, 0.96, name, transform=ax.transAxes, ha="right", va="top", fontsize=11)
    axes[0].set_ylabel("standard deviation [cm]")
    a = axes[0]
    a.text(9, 60, "code alone", color="#5d6872", fontsize=9)
    a.text(0.62, 24, "code and\nphase", color=BLUE, fontsize=9, va="center")
    a.text(1.0, 0.13, "ambiguities known", color=GREEN, fontsize=9)
    axes[1].text(27, 7.5, r"$t^{-3/2}$", color="#b36b08", fontsize=10)
    fig.tight_layout()
    save(fig, "ch15-convergence")


def tracks():
    fig = plt.figure(figsize=(4.8, 4.6))
    ax = fig.add_subplot(projection="polar")
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    for start in np.arange(6) * 11700.0:
        path = np.array([directions(start + s, PLACE) for s in np.arange(0, 3601, 300)])
        for k in range(24):
            p = path[:, k]
            if (p[:, 2] < np.sin(np.radians(7))).any():
                continue
            az, r = np.unwrap(np.arctan2(p[:, 0], p[:, 1])), np.hypot(p[:, 0], p[:, 1])
            colour = BLUE if abs(p[-1, 1] - p[0, 1]) > abs(p[-1, 0] - p[0, 0]) else ORANGE
            ax.plot(az, r, color=colour, lw=1.3)
            ax.annotate("", xy=(az[-1], r[-1]), xytext=(az[-2], r[-2]), arrowprops=dict(arrowstyle="-|>", color=colour, lw=1.0, mutation_scale=9))
    ax.set_rlim(0, 1)
    ax.set_rticks([0.5, np.cos(np.radians(30))])
    ax.set_yticklabels([])
    for r, name in ((0.5, "60°"), (np.cos(np.radians(30)), "30°")):
        ax.text(0.0, r, name, fontsize=8, ha="center", va="center", bbox=dict(fc="white", ec="none", pad=0.6))
    ax.set_xticks(np.radians([0, 90, 180, 270]))
    ax.set_xticklabels(["N", "E", "S", "W"])
    fig.text(0.02, 0.05, "more north-south", color=BLUE, fontsize=9)
    fig.text(0.02, 0.01, "more east-west", color="#b36b08", fontsize=9)
    save(fig, "ch15-tracks")


def signatures():
    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    e = np.linspace(6, 90, 400)
    s = np.sin(np.radians(e))
    hi = e >= 30
    c = np.linalg.lstsq(np.column_stack([np.ones(hi.sum()), s[hi]]), 1 / s[hi], rcond=None)[0]
    ax.plot(e, 1 / s, color=BLUE)
    ax.plot(e, np.ones_like(e), color=GREY)
    ax.plot(e, -s, color=ORANGE)
    ax.plot(e, c[0] + c[1] * s, color=RED, ls="--", lw=1.5)
    ax.text(12.3, 5.2, r"wet delay, $1/\sin E$", color=BLUE)
    ax.text(48, 0.25, "clock, 1", color="#5d6872")
    ax.text(60, -1.75, r"height, $-\sin E$", color="#b36b08")
    ax.text(31, 2.5, f"clock and height together: {c[0]:.2f} {'+' if c[1] > 0 else '−'} {abs(c[1]):.2f} sin E", color=RED)
    ax.set_xlim(5, 90)
    ax.set_ylim(-2.2, 9)
    ax.set_xlabel("elevation [°]")
    ax.set_ylabel("effect on the range [m per m]")
    fig.tight_layout()
    save(fig, "ch15-signatures")


def session_length():
    t = np.array([0.5, 1, 2, 24])
    flo = np.array([[58.6, 21.1, 44.7], [27.2, 10.0, 25.5], [14.0, 5.3, 15.0], [4.0, 1.5, 5.5]])
    fix = np.array([[4.9, 5.3, 17.9], [3.6, 4.2, 14.2], [3.1, 3.3, 11.8], [0.6, 1.5, 6.6]])
    fig, axes = plt.subplots(1, 3, figsize=(8.6, 3.4), sharey=True)
    for i, (ax, name) in enumerate(zip(axes, ("east", "north", "up"))):
        ax.loglog(t, flo[:, i], "o-", color=BLUE, ms=5)
        ax.loglog(t, fix[:, i], "s-", color=GREEN, ms=5)
        ax.set_xticks(t)
        ax.set_xticklabels(["0.5", "1", "2", "24"])
        ax.set_yticks([1, 3, 10, 30, 100])
        ax.set_yticklabels(["1", "3", "10", "30", "100"])
        ax.minorticks_off()
        ax.set_ylim(0.5, 100)
        ax.set_xlabel("length of the session [h]")
        ax.text(0.97, 0.96, name, transform=ax.transAxes, ha="right", va="top", fontsize=11)
    axes[0].set_ylabel("RMS error [mm]")
    axes[0].text(1.25, 28, "float", color=BLUE)
    axes[0].text(0.6, 2.4, "integer", color=GREEN)
    fig.tight_layout()
    save(fig, "ch15-session-length")


convergence()
tracks()
signatures()
session_length()
