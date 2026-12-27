"""Figures of chapter 5 (filtering and smoothing)."""

import numpy as np
from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save


def processes():
    rng = np.random.default_rng(3)
    dt, n, paths = 10.0, 361, 5
    t = np.arange(n) * dt / 60.0
    fig, axes = plt.subplots(1, 3, figsize=(8.4, 2.9), sharey=True)
    white = rng.normal(size=(n, paths))
    walk = np.vstack([np.zeros((1, paths)), np.cumsum(0.05 * np.sqrt(dt) * rng.normal(size=(n - 1, paths)), axis=0)])
    phi = np.exp(-dt / 300.0)
    gm = np.empty((n, paths))
    gm[0] = rng.normal(size=paths)
    for k in range(1, n):
        gm[k] = phi * gm[k - 1] + np.sqrt(1 - phi ** 2) * rng.normal(size=paths)
    colors = [BLUE, ORANGE, GREEN, RED, GREY]
    for ax, data, name in zip(axes, (white, walk, gm), ("white noise", "random walk", "Gauss-Markov process")):
        for i in range(paths):
            if ax is axes[0]:
                ax.plot(t, data[:, i], ".", ms=1.8, color=colors[i])
            else:
                ax.plot(t, data[:, i], lw=1.0, color=colors[i])
        s = 0.05 * np.sqrt(t * 60.0) if ax is axes[1] else np.ones(n)
        for sign in (-1, 1):
            ax.plot(t, sign * s, color=INK, ls="--", lw=1.3)
        ax.set_xlabel("time [min]")
        ax.text(1, 6.4, name, va="center")
        ax.set_xlim(0, 60)
        ax.set_xticks([0, 20, 40, 60])
    axes[0].set_ylim(-7, 7.2)
    axes[0].set_yticks([-6, -3, 0, 3, 6])
    axes[0].set_ylabel("value")
    fig.tight_layout()
    save(fig, "ch05-processes")


def process_noise():
    rng = np.random.default_rng(8)
    n = 240
    k = np.arange(n)
    truth = np.minimum(k, 130) * 0.4
    obs = truth + 10.0 * rng.normal(size=n)
    t = k * 0.5
    fig, ax = plt.subplots(figsize=(7.2, 3.7))
    ax.plot(t, obs, ".", color=GREY, ms=3.5)
    for q, color in ((0.015, RED), (0.6, BLUE), (6.0, ORANGE)):
        x, var, out = obs[0], 100.0, []
        for y in obs:
            var += q ** 2
            gain = var / (var + 100.0)
            x, var = x + gain * (y - x), (1 - gain) * var
            out.append(x)
        ax.plot(t, out, color=color, lw=1.1 if color == ORANGE else 2.0, zorder=2 if color == ORANGE else 3)
    ax.plot(t, truth, color=INK, lw=1.4, ls="--", zorder=4)
    ax.annotate("truth", (56, 44.8), (47, 66), arrowprops=dict(arrowstyle="-", color=INK, lw=0.8))
    ax.annotate("too much noise", (24.7, 27.0), (6, 52), color=ORANGE, arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.8))
    ax.annotate("reasonable", (103, 54.0), (101, 76), color=BLUE, arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.8))
    ax.annotate("too little noise", (60, 23.0), (62, 9), color=RED, arrowprops=dict(arrowstyle="-", color=RED, lw=0.8))
    ax.set_xlabel("time [min]")
    ax.set_ylabel("quantity [mm]")
    ax.set_xlim(0, 120)
    save(fig, "ch05-process-noise")


def smoother():
    n, sp, sl = 120, 0.5, 0.005
    rng = np.random.default_rng(28)
    e_p, e_l = sp * rng.normal(size=n), sl * rng.normal(size=n)
    k = np.arange(1, n + 1)
    amb = np.cumsum(e_l - e_p) / k                      # error of the estimated ambiguity
    fig, ax = plt.subplots(figsize=(7.2, 3.5))
    s = sp / np.sqrt(k)
    ax.fill_between(k, -s, s, color=BLUE, alpha=0.13, lw=0)
    s = np.full(n, sp / np.sqrt(n))
    ax.fill_between(k, -s, s, color=ORANGE, alpha=0.25, lw=0)
    ax.plot(k, e_l - amb, color=BLUE)
    ax.plot(k, e_l - amb[-1], color=ORANGE)
    ax.axhline(0, color=INK, lw=0.8)
    ax.text(9, -0.36, "filter", color=BLUE)
    ax.text(76, 0.105, "smoother", color=ORANGE)
    ax.set_xlabel("epoch")
    ax.set_ylabel("error of the coordinate [m]")
    ax.set_xlim(1, n)
    ax.set_ylim(-0.65, 0.55)
    save(fig, "ch05-smoother")


if __name__ == "__main__":
    processes()
    process_noise()
    smoother()
